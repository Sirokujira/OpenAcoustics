/* mesh.c — 三角形メッシュの室 (.ofdx acoustic.room.mesh — OpenFDTD-X の ADR-0019)
 *
 * 室の境界を、閉じた三角形メッシュで与える。2 方向に傾いた面・曲がった壁・CAD で
 * 作った室のためのもので、キーが無ければ何もしない (従来の直方体の室)。
 *
 *   ac_mesh_prepare  : 点検 (閉じているか・向き・.ofd の範囲) と、容積・表面積
 *                      (どちらも格子ではなくメッシュから厳密に)。使えない形は、理由と
 *                      場所を出して失敗させる (形を勝手に変えない)
 *   ac_mesh_voxelize : セルの中心を通る 3 方向の格子線と三角形の交点を求め、x 方向の
 *                      線で、セルの中心が室の中にあるかを決める (交点を奇数個過ぎた所が中)
 *   ac_mesh_tri      : 流体と室の外の間の格子面が、どの三角形を表しているか (その面を
 *                      横切る格子線の、最も近い交点)。材質と、階段の面積の補正
 *                      s = |nx|+|ny|+|nz| (fdtd.c の fill_slope と同じ考え方) に使う
 *   ac_mesh_close    : 1 セルより薄い壁。両側のセルが流体になり、そのままでは音が
 *                      抜けてしまうので、間の格子面を剛な壁として閉じる
 *
 * 幾何音響側 (ga_mesh.c) と同じキー・同じ点検だが、別バイナリなので実装は共有しない。
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "acoustic.h"

#define AC_MESH_AMIN   1e-12    /* これより小さい三角形は面積 0 とみなす [m^2] */
#define AC_MESH_THIN   1e-3     /* 高さがこれより細い三角形は法線を信用しない (丸めで決まる) [m] */
#define AC_MESH_SIDE   2e-6     /* 面の表と裏を調べる点を面から離す距離 [m] */
#define AC_MESH_TOUCH  4e-6     /* これより近い 2 面は接しているとみなす [m] */
/* 格子線をセルの中心からずらす量 [セル]。きりのよい座標の頂点や辺を、ちょうど
 * 通らないようにする。中心に載った壁は「中心より手前」にそろう (AC_MESH_TIE) */
#define AC_MESH_OFF_U  1.3e-7
#define AC_MESH_OFF_W  2.7e-7
#define AC_MESH_TIE    2e-7

static double mdot(const double a[3], const double b[3])
{
	return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static const double *vert(const ac_mesh_t *m, int t, int k)
{
	return m->v + 3 * (size_t)m->t[3 * (size_t)t + k];
}

/* ── 軸に平行な線と三角形の交差 ─────────────────────────────────── */

/* 辺 a -> b に対して点 (pu, pw) がどちら側にあるか (u-w 平面で、左が正)。どちらの
 * 三角形から見ても、番号の小さい頂点から大きい頂点へ計算する : 辺を共有する 2 枚で
 * 丸めまで同じ値になり、線が辺のそばを通っても数え落としや二重数えが起きない */
static double edge_side(const ac_mesh_t *m, int a, int b, int u, int w, double pu, double pw)
{
	const double *p = m->v + 3 * (size_t)((a < b) ? a : b);
	const double *q = m->v + 3 * (size_t)((a < b) ? b : a);
	double e = (q[u] - p[u]) * (pw - p[w]) - (q[w] - p[w]) * (pu - p[u]);
	if (e == 0.0) e = 1e-300;
	return (a < b) ? e : -e;
}

/* 軸 ax に平行な線 (pu, pw) が三角形 t を通るか。戻り値 +1 : 三角形の法線 (頂点の
 * 並びの右ねじ) が線の向き、-1 : 逆、0 : 通らない。*x は交点の座標 (3 頂点の内分
 * なので、必ず三角形の範囲に入る) */
static int line_cross(const ac_mesh_t *m, int t, int ax, double pu, double pw, double *x)
{
	const int u = (ax + 1) % 3, w = (ax + 2) % 3;
	const int *q = m->t + 3 * (size_t)t;
	const double a = edge_side(m, q[1], q[2], u, w, pu, pw);
	const double b = edge_side(m, q[2], q[0], u, w, pu, pw);
	const double c = edge_side(m, q[0], q[1], u, w, pu, pw);
	if (!((a > 0.0 && b > 0.0 && c > 0.0) || (a < 0.0 && b < 0.0 && c < 0.0))) return 0;
	*x = (a * vert(m, t, 0)[ax] + b * vert(m, t, 1)[ax] + c * vert(m, t, 2)[ax]) / (a + b + c);
	return (a > 0.0) ? 1 : -1;
}

/* 点 p から +x へ向かう半直線が面を抜ける回数の偶奇 (1 = 中) */
static int parity(const ac_mesh_t *m, const double p[3])
{
	int t, n = 0;
	for (t = 0; t < m->nt; t++) {
		const double *a = vert(m, t, 0), *b = vert(m, t, 1), *c = vert(m, t, 2);
		double x;
		if ((a[1] < p[1]) == (b[1] < p[1]) && (a[1] < p[1]) == (c[1] < p[1])) continue;
		if ((a[2] < p[2]) == (b[2] < p[2]) && (a[2] < p[2]) == (c[2] < p[2])) continue;
		if (line_cross(m, t, 0, p[1], p[2], &x) != 0 && x > p[0]) n++;
	}
	return n & 1;
}

int ac_mesh_inside(const ac_mesh_t *m, const double p[3])
{
	const double q[3] = { p[0], p[1] + 1.3e-9, p[2] + 2.7e-9 };   /* 頂点・辺をちょうど通らない */
	int k;
	for (k = 0; k < 3; k++) if (p[k] < m->lo[k] || p[k] > m->hi[k]) return 0;
	return parity(m, q);
}

/* ── 点検 ──────────────────────────────────────────────────────── */

typedef struct { int a, b, t, dir; } medge_t;      /* 辺 (a < b)。dir +1 : 三角形の中で a -> b */

static int edge_cmp(const void *x, const void *y)
{
	const medge_t *p = (const medge_t *)x, *q = (const medge_t *)y;
	if (p->a != q->a) return (p->a < q->a) ? -1 : 1;
	if (p->b != q->b) return (p->b < q->b) ? -1 : 1;
	if (p->t != q->t) return (p->t < q->t) ? -1 : 1;
	return (p->dir > q->dir) - (p->dir < q->dir);
}

static int uf_find(int *u, int a)
{
	while (u[a] != a) { u[a] = u[u[a]]; a = u[a]; }
	return a;
}

/* 番号・座標・三角形の数 */
static int check_input(ac_t *ac)
{
	const ac_mesh_t *m = ac->mesh;
	int i;
	if (ac->nfill > 0) {
		ac_err(ac, ".ofdx acoustic.room has both \"fill\" and \"mesh\" — use only one "
		       "of them to describe the room");
		return 1;
	}
	if (m->nv < 4 || m->nt < 4) {
		ac_err(ac, ".ofdx acoustic.room.mesh: %d vertices and %d triangles cannot "
		       "enclose a room", m->nv, m->nt);
		return 1;
	}
	for (i = 0; i < 3 * m->nv; i++)
		if (!(fabs(m->v[i]) < 1e6)) {
			ac_err(ac, ".ofdx acoustic.room.mesh: vertex %d has a bad coordinate (%g)",
			       i / 3, m->v[i]);
			return 1;
		}
	for (i = 0; i < 3 * m->nt; i++)
		if (m->t[i] < 0 || m->t[i] >= m->nv) {
			ac_err(ac, ".ofdx acoustic.room.mesh: triangle %d of parts[%d] refers to "
			       "vertex %d, but there are %d vertices (numbers start at 0)",
			       i / 3 - m->pt[m->part[i / 3]].t0, m->part[i / 3], m->t[i], m->nv);
			return 1;
		}
	return 0;
}

/* どの辺も偶数枚の三角形が使い (閉じている)、向きが打ち消し合う (そろっている) か。
 * つながった面の組を uf に作る */
static int check_edges(ac_t *ac, int *uf)
{
	const ac_mesh_t *m = ac->mesh;
	const int ne = 3 * m->nt;
	medge_t *e = (medge_t *)malloc((size_t)ne * sizeof(medge_t));
	int i, j, nopen = 0, nflip = 0, io = 0, jf = 0;
	if (!e) {
		ac_err(ac, "out of memory (room mesh, %d edges)", ne);
		return 1;
	}
	for (i = 0; i < ne; i++) {
		const int t = i / 3, a = m->t[i], b = m->t[3 * t + (i % 3 + 1) % 3];
		e[i].a = (a < b) ? a : b;
		e[i].b = (a < b) ? b : a;
		e[i].t = t;
		e[i].dir = (a < b) ? 1 : -1;
	}
	for (i = 0; i < m->nt; i++) uf[i] = i;
	qsort(e, (size_t)ne, sizeof(medge_t), edge_cmp);
	for (i = 0; i < ne; i = j) {
		int sum = 0;
		for (j = i; j < ne && e[j].a == e[i].a && e[j].b == e[i].b; j++) {
			const int p = uf_find(uf, e[i].t), q = uf_find(uf, e[j].t);
			if (p < q) uf[q] = p;
			else uf[p] = q;
			sum += e[j].dir;
		}
		if (e[i].a == e[i].b) continue;        /* 同じ頂点を 2 回使う三角形 */
		if ((j - i) % 2) { if (nopen++ == 0) io = i; }
		else if (sum != 0) { if (nflip++ == 0) jf = i; }
	}
	if (nopen || nflip) {
		const medge_t *q = &e[nopen ? io : jf];
		const double *a = m->v + 3 * (size_t)q->a, *b = m->v + 3 * (size_t)q->b;
		const int t = q->t - m->pt[m->part[q->t]].t0, p = m->part[q->t];
		if (nopen)
			ac_err(ac, ".ofdx acoustic.room.mesh is not closed: %d edge(s) are used by an "
			       "odd number of triangles, first at (%.4g, %.4g, %.4g) - (%.4g, %.4g, "
			       "%.4g) m, triangle %d of parts[%d]. Fill the hole, and let "
			       "neighbouring triangles share vertex numbers", nopen, a[0], a[1], a[2],
			       b[0], b[1], b[2], t, p);
		else
			ac_err(ac, ".ofdx acoustic.room.mesh: the triangles are not oriented "
			       "consistently at %d edge(s), first at (%.4g, %.4g, %.4g) - (%.4g, "
			       "%.4g, %.4g) m, triangle %d of parts[%d]. List the vertices of all "
			       "triangles in the same turning direction (seen from inside the room)",
			       nflip, a[0], a[1], a[2], b[0], b[1], b[2], t, p);
		free(e);
		return 1;
	}
	free(e);
	return 0;
}

/* 三角形の法線 n (頂点の並びの右ねじ、面積 0 なら 0) と面積。*thin : 細くて法線を
 * 信用できない */
static double tri_normal(const ac_mesh_t *m, int t, double n[3], int *thin)
{
	const double *a = vert(m, t, 0), *b = vert(m, t, 1), *c = vert(m, t, 2);
	double u[3], w[3], l, l2 = 0.0, s;
	int k;
	for (k = 0; k < 3; k++) { u[k] = b[k] - a[k]; w[k] = c[k] - a[k]; }
	n[0] = u[1] * w[2] - u[2] * w[1];
	n[1] = u[2] * w[0] - u[0] * w[2];
	n[2] = u[0] * w[1] - u[1] * w[0];
	l = sqrt(mdot(n, n));                      /* = 2 x 面積 */
	for (k = 0; k < 3; k++) n[k] = (0.5 * l >= AC_MESH_AMIN) ? n[k] / l : 0.0;
	l2 = (mdot(u, u) > mdot(w, w)) ? mdot(u, u) : mdot(w, w);
	s = mdot(u, u) + mdot(w, w) - 2.0 * mdot(u, w);
	if (s > l2) l2 = s;                        /* 最も長い辺の 2 乗 */
	*thin = 0.5 * l < AC_MESH_AMIN || l < AC_MESH_THIN * sqrt(l2);
	return 0.5 * l;
}

/* つながった面の組ごとに、法線が室の側を向くように頂点の並びをそろえる。ある点が
 * 室の中か = 半直線が面を奇数回抜けるか (柱のような内側の殻の中は外になる)。
 * 組の中の大きい三角形から順に、すぐ表とすぐ裏を調べる */
typedef struct { int t; double area; } mord_t;

static int ord_cmp(const void *x, const void *y)
{
	const mord_t *p = (const mord_t *)x, *q = (const mord_t *)y;
	if (p->area != q->area) return (p->area > q->area) ? -1 : 1;
	return (p->t > q->t) - (p->t < q->t);
}

static int orient(ac_t *ac, int *uf, const double *area, int *ncomp, int *nspace)
{
	ac_mesh_t *m = ac->mesh;
	mord_t *so = (mord_t *)malloc((size_t)m->nt * sizeof(mord_t));
	signed char *st = (signed char *)calloc((size_t)m->nt, 1);  /* 組の代表 : 1 そのまま、-1 裏返す */
	double *vol = (double *)calloc((size_t)m->nt, sizeof(double));
	int i, k, t, bad = -1, rc = 1;
	if (!so || !st || !vol) {
		ac_err(ac, "out of memory (room mesh)");
		goto done;
	}
	for (t = 0; t < m->nt; t++) { so[t].t = t; so[t].area = area[t]; }
	qsort(so, (size_t)m->nt, sizeof(mord_t), ord_cmp);
	for (i = 0; i < m->nt; i++) {
		const int q = so[i].t, r = uf_find(uf, q);
		double n[3], a[3], b[3];
		int thin, ia;
		if (st[r]) continue;
		tri_normal(m, q, n, &thin);
		if (thin) continue;
		for (k = 0; k < 3; k++) {      /* 三角形の中の、対称でない点 */
			const double x = 0.4142135 * vert(m, q, 0)[k] + 0.3257814 * vert(m, q, 1)[k]
			               + 0.2600051 * vert(m, q, 2)[k];
			a[k] = x + AC_MESH_SIDE * n[k];
			b[k] = x - AC_MESH_SIDE * n[k];
		}
		ia = parity(m, a);
		if (ia == parity(m, b)) continue;      /* 他の面と接している。別の三角形で調べる */
		st[r] = ia ? 1 : -1;
	}
	*ncomp = *nspace = 0;
	for (t = 0; t < m->nt; t++) {
		const int r = uf_find(uf, t);
		double *n = m->n + 3 * (size_t)t;
		int thin;
		if (r == t) (*ncomp)++;
		if (st[r] < 0) {
			const int x = m->t[3 * t + 1];
			m->t[3 * t + 1] = m->t[3 * t + 2];
			m->t[3 * t + 2] = x;
		}
		tri_normal(m, t, n, &thin);
		if (!st[r] && !thin && bad < 0) bad = t;
		vol[r] -= area[t] * mdot(vert(m, t, 0), n);
	}
	for (t = 0; t < m->nt; t++) if (vol[t] > 0.0) (*nspace)++;     /* 外側を囲む面の数 */
	if (bad >= 0) {
		const double *p = vert(m, bad, 0);
		ac_err(ac, ".ofdx acoustic.room.mesh: a surface near (%.4g, %.4g, %.4g) m coincides "
		       "everywhere with another surface (a wall of zero thickness) — remove one of "
		       "them", p[0], p[1], p[2]);
		goto done;
	}
	rc = 0;
done:
	free(so);
	free(st);
	free(vol);
	return rc;
}

int ac_mesh_prepare(ac_t *ac)
{
	ac_mesh_t *m = ac->mesh;
	const double lo[3] = { ac->x0, ac->y0, ac->z0 }, hi[3] = { ac->x1, ac->y1, ac->z1 };
	const double tol = 1e-6 * ac->dx;
	double *area = NULL, c0[3];
	int *uf = NULL, i, k, t, nz = 0, ncomp = 0, nspace = 0, rc = 1;

	if (check_input(ac)) return 1;
	m->n = (double *)calloc(3 * (size_t)m->nt, sizeof(double));
	area = (double *)malloc((size_t)m->nt * sizeof(double));
	uf = (int *)malloc((size_t)m->nt * sizeof(int));
	if (!m->n || !area || !uf) {
		ac_err(ac, "out of memory (room mesh, %d triangles)", m->nt);
		goto done;
	}
	for (k = 0; k < 3; k++) { m->lo[k] = 1e300; m->hi[k] = -1e300; }
	for (t = 0; t < m->nt; t++) {
		double n[3];
		int thin;
		area[t] = tri_normal(m, t, n, &thin);
		if (area[t] < AC_MESH_AMIN) nz++;
		for (i = 0; i < 3; i++)
			for (k = 0; k < 3; k++) {
				const double x = vert(m, t, i)[k];
				if (x < m->lo[k]) m->lo[k] = x;
				if (x > m->hi[k]) m->hi[k] = x;
			}
	}
	if (check_edges(ac, uf)) goto done;
	if (m->nt - nz < 4) {
		ac_err(ac, ".ofdx acoustic.room.mesh has no volume (all triangles are degenerate)");
		goto done;
	}
	if (orient(ac, uf, area, &ncomp, &nspace)) goto done;
	for (k = 0; k < 3; k++)                    /* 室のまわりに 1 セル以上の余白が要る */
		if (m->lo[k] < lo[k] + ac->dx - tol || m->hi[k] > hi[k] - ac->dx + tol) {
			ac_err(ac, "the room mesh spans [%.6g, %.6g] m in %c, but the .ofd mesh range "
			       "is [%.6g, %.6g] m — it must be at least one cell (%.4g m) wider on "
			       "each side", m->lo[k], m->hi[k], "xyz"[k], lo[k], hi[k], ac->dx);
			goto done;
		}

	/* 容積 : 閉じた面の発散定理 V = -(1/3) sum A (x . n) (n は室の側)。原点は中央 */
	m->vol = m->stot = 0.0;
	for (k = 0; k < 3; k++) c0[k] = 0.5 * (m->lo[k] + m->hi[k]);
	for (t = 0; t < m->nt; t++) {
		const double *a = vert(m, t, 0), *n = m->n + 3 * (size_t)t;
		m->vol -= area[t] * ((a[0] - c0[0]) * n[0] + (a[1] - c0[1]) * n[1]
		                     + (a[2] - c0[2]) * n[2]) / 3.0;
		m->stot += area[t];
		m->pt[m->part[t]].area += area[t];
	}
	ac_log(ac, "room mesh: %d triangles, %d vertices, %d part(s), %d closed surface(s) — "
	       "V = %.6g m^3, S = %.6g m^2; the walls of the .ofd mesh range are not used",
	       m->nt, m->nv, m->np, ncomp, m->vol, m->stot);
	if (nz > 0)
		ac_log(ac, "room mesh: %d triangle(s) without area are ignored", nz);
	if (nspace > 1)
		ac_log(ac, "warning: the room mesh encloses %d separate spaces — V and S are their "
		       "sum, and no sound passes between them", nspace);
	rc = 0;
done:
	free(area);
	free(uf);
	return rc;
}

/* ── 格子線との交点 ────────────────────────────────────────────── */

/* 軸 ax の線の数と原点・セル数 */
static void line_dims(const ac_t *ac, int ax, int *u, int *w, int *nu, int *nw, double o[3])
{
	const int n[3] = { ac->nx, ac->ny, ac->nz };
	o[0] = ac->x0; o[1] = ac->y0; o[2] = ac->z0;
	*u = (ax + 1) % 3;
	*w = (ax + 2) % 3;
	*nu = n[*u];
	*nw = n[*w];
}

/* 軸 ax に平行な全部の格子線と三角形の交点を、線ごとに座標の順で並べる */
static int make_lines(ac_t *ac, int ax)
{
	ac_mesh_t *m = ac->mesh;
	const double dx = ac->dx;
	double o[3];
	int u, w, nu, nw, t, pass, k, i, j;
	int *ls;
	line_dims(ac, ax, &u, &w, &nu, &nw, o);
	ls = m->ls[ax] = (int *)calloc((size_t)nu * nw + 1, sizeof(int));
	if (!ls) goto oom;
	for (pass = 0; pass < 2; pass++) {         /* 数えてから、並べる */
		for (t = 0; t < m->nt; t++) {
			const double *p[3];
			double wl = 1e300, wh = -1e300;
			int j0, j1;
			for (k = 0; k < 3; k++) {
				p[k] = vert(m, t, k);
				if (p[k][w] < wl) wl = p[k][w];
				if (p[k][w] > wh) wh = p[k][w];
			}
			j0 = (int)ceil((wl - o[w]) / dx - 0.5 - 1e-6);
			j1 = (int)floor((wh - o[w]) / dx - 0.5 + 1e-6);
			if (j0 < 0) j0 = 0;
			if (j1 > nw - 1) j1 = nw - 1;
			for (j = j0; j <= j1; j++) {       /* この行で三角形が占める範囲だけを調べる */
				const double pw = o[w] + (j + 0.5 + AC_MESH_OFF_W) * dx;
				double ul = 1e300, uh = -1e300;
				int i0, i1;
				for (k = 0; k < 3; k++) {
					const double *a = p[k], *b = p[(k + 1) % 3];
					double f, x;
					if ((a[w] < pw) == (b[w] < pw)) continue;
					f = (pw - a[w]) / (b[w] - a[w]);
					x = a[u] + f * (b[u] - a[u]);
					if (x < ul) ul = x;
					if (x > uh) uh = x;
				}
				if (ul > uh) continue;
				i0 = (int)ceil((ul - o[u]) / dx - 0.5 - 1e-6);
				i1 = (int)floor((uh - o[u]) / dx - 0.5 + 1e-6);
				if (i0 < 0) i0 = 0;
				if (i1 > nu - 1) i1 = nu - 1;
				for (i = i0; i <= i1; i++) {
					const int l = j * nu + i;
					ac_mcross_t c;
					c.tri = t;
					c.dir = line_cross(m, t, ax, o[u] + (i + 0.5 + AC_MESH_OFF_U) * dx, pw, &c.x);
					if (c.dir == 0) continue;
					if (pass == 1) m->cr[ax][ls[l + 1]] = c;
					ls[l + 1]++;
				}
			}
		}
		if (pass == 0) {
			/* 数を先頭の位置に直す。2 巡目は ls[l+1] を「線 l の次に書く位置」に使い、
			 * 書き終わると線 l の終わり (= 線 l+1 の先頭) になる */
			int sum = 0;
			for (i = 0; i < nu * nw; i++) { const int c = ls[i + 1]; ls[i + 1] = sum; sum += c; }
			m->cr[ax] = (ac_mcross_t *)malloc((size_t)(sum > 0 ? sum : 1) * sizeof(ac_mcross_t));
			if (!m->cr[ax]) goto oom;
		}
	}
	for (i = 0; i < nu * nw; i++)              /* 線の中は座標の順 (同じなら三角形の番号の順) */
		for (j = ls[i] + 1; j < ls[i + 1]; j++) {
			const ac_mcross_t c = m->cr[ax][j];
			for (k = j; k > ls[i]; k--) {
				const ac_mcross_t *q = &m->cr[ax][k - 1];
				if (q->x < c.x || (q->x == c.x && q->tri < c.tri)) break;
				m->cr[ax][k] = *q;
			}
			m->cr[ax][k] = c;
		}
	return 0;
oom:
	ac_err(ac, "out of memory (room mesh, grid lines)");
	return 1;
}

/* 交点 c の次のセル : 中心が交点より先にある最初のセル */
static int cell_after(const ac_t *ac, int ax, double x)
{
	const double o = (ax == 0) ? ac->x0 : (ax == 1) ? ac->y0 : ac->z0;
	return (int)ceil((x - o) / ac->dx - 0.5 - AC_MESH_TIE);
}

/* 線に沿って、室に入る・出るを順に数える。中に 1 回だけ入っていなければ、面どうしが
 * 突き抜けている。厚さ 0 の壁 (同じ位置で出てすぐ入る) も使えない。格子線が通らない
 * 小さな重なりは分からない (格子にも出ない。幾何音響側は辺ごとに厳密に調べる) */
static int check_lines(ac_t *ac, int ax)
{
	const ac_mesh_t *m = ac->mesh;
	double o[3];
	int u, w, nu, nw, l, i, j;
	line_dims(ac, ax, &u, &w, &nu, &nw, o);
	for (l = 0; l < nu * nw; l++) {
		int in = 0;
		for (i = m->ls[ax][l]; i < m->ls[ax][l + 1]; i = j) {
			const ac_mcross_t *c = &m->cr[ax][i];
			const double na = fabs(m->n[3 * (size_t)c->tri + ax]);
			const double tol = (na > 0.04) ? AC_MESH_TOUCH / na : 1e-4;
			const int was = in;
			double x[3];
			for (j = i; j < m->ls[ax][l + 1] && m->cr[ax][j].x - c->x < tol; j++)
				in += m->cr[ax][j].dir;
			x[ax] = c->x;
			x[u] = o[u] + (l % nu + 0.5) * ac->dx;
			x[w] = o[w] + (l / nu + 0.5) * ac->dx;
			if (in < 0 || in > 1) {
				ac_err(ac, ".ofdx acoustic.room.mesh: surfaces cross each other near (%.4g, "
				       "%.4g, %.4g) m (triangle %d of parts[%d]) — merge the solids into "
				       "one surface first", x[0], x[1], x[2],
				       c->tri - m->pt[m->part[c->tri]].t0, m->part[c->tri]);
				return 1;
			}
			if (was == 1 && in == 1 && j - i == 2 &&
			    mdot(m->n + 3 * (size_t)c->tri, m->n + 3 * (size_t)c[1].tri) < -0.999) {
				ac_err(ac, ".ofdx acoustic.room.mesh: two surfaces coincide near (%.4g, "
				       "%.4g, %.4g) m and form a wall of zero thickness — remove both to "
				       "join the two spaces, or give the wall a thickness", x[0], x[1], x[2]);
				return 1;
			}
		}
	}
	return 0;
}

/* 室の外 (セルの中心がメッシュの外) のセルに out[] = 1 を書く */
int ac_mesh_voxelize(ac_t *ac, unsigned char *out)
{
	ac_mesh_t *m = ac->mesh;
	const int nx = ac->nx, ny = ac->ny, nz = ac->nz;
	size_t nin = 0;
	int ax, i, j, k, c;
	for (ax = 0; ax < 3; ax++)
		if (make_lines(ac, ax) || check_lines(ac, ax)) return 1;
	memset(out, 1, (size_t)nx * ny * nz);
	for (k = 0; k < nz; k++)
		for (j = 0; j < ny; j++) {
			unsigned char *row = out + ((size_t)k * ny + j) * nx;
			const int l = k * ny + j;          /* 軸 0 : u = y, w = z */
			for (c = m->ls[0][l]; c + 1 < m->ls[0][l + 1]; c += 2) {
				int a = cell_after(ac, 0, m->cr[0][c].x);
				int b = cell_after(ac, 0, m->cr[0][c + 1].x);
				if (a < 0) a = 0;
				if (b > nx) b = nx;
				for (i = a; i < b; i++) { row[i] = 0; nin++; }
			}
		}
	m->gvol = nin * ac->dx * ac->dx * ac->dx;
	ac_log(ac, "room mesh: %zu cells inside — V = %.6g m^3 on the grid (%+.2f %% of the mesh "
	       "volume)", nin, m->gvol, 100.0 * (m->gvol / m->vol - 1.0));
	if (nin == 0) {
		ac_err(ac, "the room mesh contains no cell center at dx = %g m — refine the .ofd "
		       "mesh", ac->dx);
		return 1;
	}
	return 0;
}

/* 軸 ax に垂直な格子面 (セル (i,j,k) の負の側) が表している三角形 : その面を横切る
 * 格子線の、最も近い交点。無ければ -1 */
int ac_mesh_tri(const ac_t *ac, int ax, int i, int j, int k)
{
	const ac_mesh_t *m = ac->mesh;
	const int pos[3] = { i, j, k };
	const double o = (ax == 0) ? ac->x0 : (ax == 1) ? ac->y0 : ac->z0;
	const double x = o + pos[ax] * ac->dx;
	const int nu = (ax == 0) ? ac->ny : (ax == 1) ? ac->nz : ac->nx;
	const int l = pos[(ax + 2) % 3] * nu + pos[(ax + 1) % 3];
	double best = 1e300;
	int c, t = -1;
	for (c = m->ls[ax][l]; c < m->ls[ax][l + 1]; c++) {
		const double d = fabs(m->cr[ax][c].x - x);
		if (d < best) { best = d; t = m->cr[ax][c].tri; }
	}
	return t;
}

/* 1 セルより薄い壁 : 隣り合う 2 つの流体セルの中心の間で、室を出てまた入る所。向かい
 * 合う面 (法線がほぼ逆) に限り、間の格子面を更新しない (v = 0 — 両側とも剛) */
void ac_mesh_close(ac_t *ac)
{
	ac_mesh_t *m = ac->mesh;
	const int nx = ac->nx, ny = ac->ny, nz = ac->nz;
	int ax, l, c;
	for (ax = 0; ax < 3; ax++) {
		unsigned char *mask = (ax == 0) ? ac->mvx : (ax == 1) ? ac->mvy : ac->mvz;
		const int nu = (ax == 0) ? ny : (ax == 1) ? nz : nx;
		const int nw = (ax == 0) ? nz : (ax == 1) ? nx : ny;
		for (l = 0; l < nu * nw; l++)
			for (c = m->ls[ax][l] + 1; c + 1 < m->ls[ax][l + 1]; c += 2) {     /* 出る -> 入る */
				const ac_mcross_t *q = &m->cr[ax][c];
				const int f = cell_after(ac, ax, q[0].x), a = l % nu, b = l / nu;
				size_t at;
				if (f != cell_after(ac, ax, q[1].x)) continue;
				if (mdot(m->n + 3 * (size_t)q[0].tri, m->n + 3 * (size_t)q[1].tri) > -0.5) continue;
				at = (ax == 0) ? ((size_t)b * ny + a) * (nx + 1) + f
				   : (ax == 1) ? ((size_t)a * (ny + 1) + f) * nx + b
				               : ((size_t)f * ny + b) * nx + a;
				if (mask[at]) { mask[at] = 0; m->nthin++; }
			}
	}
	if (m->nthin > 0)
		ac_log(ac, "warning: the room mesh has walls thinner than one cell (%.4g m) — %ld grid "
		       "faces inside them are closed as rigid, without their absorption", ac->dx,
		       m->nthin);
}

void ac_mesh_free(ac_t *ac)
{
	ac_mesh_t *m = ac->mesh;
	int ax;
	if (!m) return;
	for (ax = 0; ax < 3; ax++) { free(m->ls[ax]); free(m->cr[ax]); }
	free(m->v);
	free(m->t);
	free(m->part);
	free(m->pt);
	free(m->n);
	free(m);
	ac->mesh = NULL;
}
