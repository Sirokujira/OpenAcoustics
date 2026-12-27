/* ga_room.c — 直方体でない室 (.ofdx acoustic.room.fill[]) の容積と表面積
 *
 * 室は .ofd のメッシュ範囲 (直方体) から、「室の外」を埋める障害物 (埋め草 —
 * 直方体と三角柱) を除いた残り。音の経路は、埋め草を普通の障害物として扱えば
 * 正しいので変えない。ここでは残りの容積と、面ごとの露出面積を求める
 * (Eyring / Sabine・計算時間・Schroeder 周波数・受音球の半径に使う)。
 *
 * 面積 : 室の壁 6 面と埋め草の面を凸多角形として始め、別の埋め草 (凸多面体) に
 *   覆われた部分を切り落とす。凸多角形から凸多面体を引いた残りは、多面体の
 *   平面で順に切って「外側」に落ちた断片の集まりになる (どれも凸)。面どうしが
 *   接する所を覆われたとみなすため、流体の側へ GA_ROOM_EPS だけずらして調べる。
 * 容積 : 閉じた面についての発散定理 V = (1/3) sum A (x . n) (n は室の外向き)。
 *   断片の和が閉じていれば厳密。
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "ga.h"

#define GA_ROOM_EPS  1e-7    /* 接触の判定でずらす距離 [m] */
#define GA_ROOM_VMAX 40      /* 断片の頂点数の上限 (4 + 切る平面の数) */

typedef struct { int nv; double v[GA_ROOM_VMAX][3]; } rpoly_t;
typedef struct { rpoly_t *p; int n, cap; } rlist_t;

static int rlist_add(rlist_t *l, const rpoly_t *q)
{
	if (q->nv < 3) return 0;
	if (l->n >= l->cap) {
		int nc = l->cap ? 2 * l->cap : 16;
		rpoly_t *np = (rpoly_t *)realloc(l->p, (size_t)nc * sizeof(rpoly_t));
		if (!np) return 1;
		l->p = np;
		l->cap = nc;
	}
	l->p[l->n++] = *q;
	return 0;
}

/* 凸多角形 q を平面 n.x = d で切る。sgn > 0 なら n.x > d の側、< 0 なら
 * n.x < d の側を out に残す (残りが無ければ nv = 0) */
static void rclip(const rpoly_t *q, const double n[3], double d, double sgn,
                  rpoly_t *out)
{
	int i, k;
	out->nv = 0;
	for (i = 0; i < q->nv; i++) {
		const double *a = q->v[i], *b = q->v[(i + 1) % q->nv];
		double fa = sgn * (a[0] * n[0] + a[1] * n[1] + a[2] * n[2] - d);
		double fb = sgn * (b[0] * n[0] + b[1] * n[1] + b[2] * n[2] - d);
		if (fa >= 0.0 && out->nv < GA_ROOM_VMAX)
			memcpy(out->v[out->nv++], a, 3 * sizeof(double));
		if (((fa > 0.0 && fb < 0.0) || (fa < 0.0 && fb > 0.0)) &&
		    out->nv < GA_ROOM_VMAX) {
			double t = fa / (fa - fb);
			for (k = 0; k < 3; k++) out->v[out->nv][k] = a[k] + t * (b[k] - a[k]);
			out->nv++;
		}
	}
	if (out->nv < 3) out->nv = 0;
}

/* 平面多角形の面積 (面積ベクトルの大きさ) */
static double rarea(const rpoly_t *q)
{
	double s[3] = { 0, 0, 0 };
	int i;
	for (i = 1; i + 1 < q->nv; i++) {
		const double *a = q->v[0], *b = q->v[i], *c = q->v[i + 1];
		double u[3], w[3];
		u[0] = b[0] - a[0]; u[1] = b[1] - a[1]; u[2] = b[2] - a[2];
		w[0] = c[0] - a[0]; w[1] = c[1] - a[1]; w[2] = c[2] - a[2];
		s[0] += u[1] * w[2] - u[2] * w[1];
		s[1] += u[2] * w[0] - u[0] * w[2];
		s[2] += u[0] * w[1] - u[1] * w[0];
	}
	return 0.5 * sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
}

/* 埋め草 o の k 番目の平面 (外向き法線 n、n.x <= d が内側)。無ければ 0 */
static int fill_plane(const ga_geom_t *o, int k, double n[3], double *d)
{
	if (o->kind == GA_SOLID_BOX) {
		if (k >= 6) return 0;
		n[0] = n[1] = n[2] = 0.0;
		n[k / 2] = (k & 1) ? 1.0 : -1.0;
		*d = (k & 1) ? o->hi[k / 2] : -o->lo[k / 2];
		return 1;
	}
	if (k >= o->nface) return 0;
	memcpy(n, o->fn[k], 3 * sizeof(double));
	*d = o->fd[k];
	return 1;
}

/* l の断片から、埋め草 o に覆われた部分を除く。断片は法線 nf の向きへ shift
 * だけずらした位置で調べる */
static int rsubtract(rlist_t *l, const ga_geom_t *o, const double nf[3], double shift)
{
	rlist_t out = { NULL, 0, 0 };
	int i, k;
	for (i = 0; i < l->n; i++) {
		rpoly_t in = l->p[i], a, b;
		double n[3], d;
		for (k = 0; in.nv > 0 && fill_plane(o, k, n, &d); k++) {
			double dd = d - shift * (n[0] * nf[0] + n[1] * nf[1] + n[2] * nf[2]);
			rclip(&in, n, dd, 1.0, &a);        /* 平面の外 : 覆われない */
			rclip(&in, n, dd, -1.0, &b);
			if (rlist_add(&out, &a)) { free(out.p); return 1; }
			in = b;
		}
		/* 全ての平面の内側に残った in は覆われているので捨てる */
	}
	free(l->p);
	*l = out;
	return 0;
}

/* 多角形 q (流体の側を向く単位法線 nf、面 1 枚) の露出面積。own = 自分の埋め草の
 * 番号 (室の壁なら -1)。*vol3 に sum A (x . 外向き法線) を足す */
static int exposed(const ga_t *g, const rpoly_t *q, const double nf[3], int own,
                   double *area, double *vol3)
{
	const double lo[3] = { g->x0, g->y0, g->z0 }, hi[3] = { g->x1, g->y1, g->z1 };
	rlist_t l = { NULL, 0, 0 };
	rpoly_t c = *q, t;
	int k, n, i;
	*area = 0.0;
	if (own >= 0)                  /* 室の外・壁に接する部分を除く */
		for (k = 0; k < 3 && c.nv > 0; k++) {
			double e[3] = { 0, 0, 0 };
			e[k] = 1.0;
			rclip(&c, e, lo[k] + GA_ROOM_EPS * (0.5 + ((nf[k] < 0.0) ? -nf[k] : 0.0)),
			      1.0, &t);
			rclip(&t, e, hi[k] - GA_ROOM_EPS * (0.5 + ((nf[k] > 0.0) ? nf[k] : 0.0)),
			      -1.0, &c);
		}
	if (rlist_add(&l, &c)) return 1;
	for (n = 0; n < g->ngeom && l.n > 0; n++) {
		if (n == own || !g->geom[n].fill_role) continue;
		if (rsubtract(&l, &g->geom[n], nf, GA_ROOM_EPS)) goto oom;
		/* 同じ平面・同じ向きの面が重なる所は、番号の若い方だけが数える */
		if (own >= 0 && n < own &&
		    rsubtract(&l, &g->geom[n], nf, -GA_ROOM_EPS)) goto oom;
	}
	for (i = 0; i < l.n; i++) {
		double a = rarea(&l.p[i]);
		const double *x = l.p[i].v[0];
		*area += a;
		/* 原点は室の中心 (桁落ちを避ける)。外向き = -nf */
		*vol3 -= a * ((x[0] - 0.5 * (lo[0] + hi[0])) * nf[0]
		            + (x[1] - 0.5 * (lo[1] + hi[1])) * nf[1]
		            + (x[2] - 0.5 * (lo[2] + hi[2])) * nf[2]);
	}
	free(l.p);
	return 0;
oom:
	free(l.p);
	return 1;
}

static void rect_poly(int ax, double coord, double ul, double uh, double vl,
                      double vh, rpoly_t *q)
{
	const int u = (ax + 1) % 3, v = (ax + 2) % 3;
	int i;
	q->nv = 4;
	for (i = 0; i < 4; i++) {
		q->v[i][ax] = coord;
		q->v[i][u] = (i == 1 || i == 2) ? uh : ul;
		q->v[i][v] = (i >= 2) ? vh : vl;
	}
}

/* 埋め草を除いた室の容積 g->vol と表面積 g->area、壁ごとの露出面積 swall、
 * 埋め草ごとの露出面積 geom[].fill_area を求める。埋め草が無ければ何もしない */
int ga_room_measure(ga_t *g, double swall[GA_NWALL])
{
	const double lo[3] = { g->x0, g->y0, g->z0 }, hi[3] = { g->x1, g->y1, g->z1 };
	double vol3 = 0.0, tot = 0.0, box = g->vol, a;
	int n, w, f;
	if (g->nfill == 0) return 0;
	for (w = 0; w < GA_NWALL; w++) {
		const int ax = w / 2, u = (ax + 1) % 3, v = (ax + 2) % 3;
		double nf[3] = { 0, 0, 0 };
		rpoly_t q;
		nf[ax] = (w & 1) ? -1.0 : 1.0;
		rect_poly(ax, (w & 1) ? hi[ax] : lo[ax], lo[u], hi[u], lo[v], hi[v], &q);
		if (exposed(g, &q, nf, -1, &swall[w], &vol3)) goto oom;
		tot += swall[w];
	}
	for (n = 0; n < g->ngeom; n++) {
		ga_geom_t *o = &g->geom[n];
		if (!o->fill_role) continue;
		o->fill_area = 0.0;
		for (f = 0; f < 6; f++) {
			double nf[3], d;
			rpoly_t q;
			if (!fill_plane(o, f, nf, &d)) break;
			if (o->kind == GA_SOLID_BOX) {
				const int ax = f / 2, u = (ax + 1) % 3, v = (ax + 2) % 3;
				rect_poly(ax, (f & 1) ? o->hi[ax] : o->lo[ax],
				          o->lo[u], o->hi[u], o->lo[v], o->hi[v], &q);
			}
			else {
				q.nv = o->fnv[f];
				memcpy(q.v, o->fv[f], (size_t)q.nv * 3 * sizeof(double));
			}
			if (exposed(g, &q, nf, n, &a, &vol3)) goto oom;
			o->fill_area += a;
		}
		tot += o->fill_area;
	}
	g->vol = vol3 / 3.0;
	g->area = tot;
	if (!(g->vol > 1e-6 * box)) {
		ga_err(g, "acoustic.room.fill leaves no room: the filled part covers the "
		       "whole mesh range (remaining volume %.4g of %.4g m^3)", g->vol, box);
		return 1;
	}
	ga_log(g, "room: %d filled part(s) removed from the mesh box — V = %.6g m^3 "
	       "(box %.6g), S = %.6g m^2; exposed walls x- %.4g, x+ %.4g, y- %.4g, "
	       "y+ %.4g, z- %.4g, z+ %.4g m^2", g->nfill, g->vol, box, g->area,
	       swall[GA_XM], swall[GA_XP], swall[GA_YM], swall[GA_YP],
	       swall[GA_ZM], swall[GA_ZP]);
	return 0;
oom:
	ga_err(g, "out of memory (room surface pieces)");
	return 1;
}
