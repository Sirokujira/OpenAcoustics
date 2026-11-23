/* ga_diffr.c — 障害物の稜線からの 1 次エッジ回折 (Biot–Tolstoy–Medwin)
 *
 * .ofdx の acoustic.ga.diffraction = true で有効 (既定 false = 従来どおり
 * 回折なし — rir.wav はビット一致)。幾何音響の直接音・鏡像は可視性で鋭く
 * 切れる (影の側は 0) ので、障害物の稜線 (楔) が作る回折波を時間領域の
 * 厳密解で足す。
 *
 * ── 定式化 (Svensson, Fred & Vanderkooy, JASA 106 (1999) 2331) ──
 * 剛な楔 (流体側の角 theta_w、nu = pi/theta_w) の有限長の稜線に対する
 * 1 次回折のインパルス応答は、稜線上の点 z を通る経路の重ね合わせ
 *   h(t) = -(nu / (4 pi)) int delta(t - (m+l)/c) beta(z) / (m l) dz
 *   beta = sum_{+-,+-} sin(phi) / (cosh(nu eta) - cos(phi)),
 *          phi = nu (pi +- theta_S +- theta_R)
 *   eta  = acosh[(m l + (z - z_S)(z - z_R)) / (r_S r_R)]
 * (m, l = 音源・受音点から z までの距離、r = 稜線からの距離、theta = 面 A
 * から流体側に測った角、z_S, z_R = 稜線方向の座標)。これは直接音を
 * delta(t - r/c)/r とする規約なので、本ソルバーの振幅規約 1/(4 pi r) に
 * 合わせて 1/(4 pi) を掛ける : 係数 -nu/(16 pi^2)。無限長の稜線では
 * Biot–Tolstoy の厳密解そのもので、
 *   - 影の境界・反射の境界で、幾何音響の音 (直接音・鏡像) が途切れる跳びを
 *     ちょうど打ち消す (全音場が境界をまたいで連続 — 検証 O)
 *   - 影の奥の高域では Keller の GTD に漸近する (検証 O)
 * 直方体の室の 90 度の角 (nu = 2) では回折が厳密に 0 (鏡像法で厳密に解ける)
 * なので、室の稜線は扱わない。
 *
 * ── 離散化 ──
 * 稜線を見かけの頂点 z0 (m + l が最小の点) で 2 つに分け、z0 からの距離 u
 * について、頂点の近くは対数刻み (影の境界の近くで被積分関数が
 * 1/(A + B u^2) 型の鋭い山になる — 解析的に積分可能で、刻みを 12 桁に
 * わたって細かくして解像する)、それより先は時間刻みの 1/4 以下になる
 * 一様刻み du = c / (8 fs) の中点則で積分する。各刻みの寄与 (値 x du) は
 * 到達時刻 (m+l)/c に鏡像と同じ 3 次ラグランジュの分数遅延で置く (標本和 =
 * 積分値、1 次モーメント = 到達時刻が厳密)。
 * 数値の桁落ち対策 : eta は acosh(1 + x) を x から直接
 * log1p(x + sqrt(x (x+2))) で、x の分子 m l + A B - r_S r_R は
 * (r_S B + r_R A)^2 / (m l + r_S r_R - A B) の形で求める (頂点の近くで
 * x ~ u^2 が 1e-16 を下回っても相対精度を保つ)。分母は
 * 2 sinh^2(nu eta/2) + 2 sin^2(phi/2) (cosh - cos の差を引き算しない)。
 *
 * ── 範囲 (正直な現状) ──
 *   - 1 次の回折だけ (音源 -> 稜線 -> 受音点)。2 次の回折 (稜線から稜線)、
 *     反射と組み合わさった回折 (床で反射してから稜線で回折する等) は扱わない。
 *   - 剛な楔の厳密解。障害物に吸音の材質があっても回折は剛体として計算する
 *     (solver.log に warning)。
 *   - 対象は直方体 (12 本) と多面体 (三角柱・角錐台の稜線)。曲面の障害物
 *     (楕円体・楕円柱・円錐台) の稜線 (端面の縁の円など) は扱わない。
 *   - 室の壁に接している稜線 (床に置いた箱の底の 4 本など) は扱わない —
 *     流体側の楔は壁と障害物の面で 90 度になり、回折は厳密に 0
 *     (直方体の箱なら厳密、斜めの面なら近似 — log に本数を出す)。
 *   - 稜線上の点の可視性 (音源 -> 点、点 -> 受音点) は他の障害物で判定する
 *     (自分自身の凸形状は、楔の流体側にいる限り経路を遮らない)。稜線の
 *     流体側にいない音源・受音点 (形状の裏側) からは回折しない。
 *   - 空気吸収と音源の指向性は頂点の経路で評価する (稜線に沿って一定とみなす)。
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ga.h"

#define GA_DIF_GROW    0.04     /* 刻みの伸び率 (頂点からの距離に対する比) */
#define GA_DIF_UMIN    1e-12    /* 対数刻みの最小 (稜線長に対する比) */
#define GA_DIF_WALLEPS 1e-9     /* 稜線が室の壁の上にあるとみなす距離 [m] */

static double dot3(const double a[3], const double b[3])
{
	return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void cross3(const double a[3], const double b[3], double c[3])
{
	c[0] = a[1] * b[2] - a[2] * b[1];
	c[1] = a[2] * b[0] - a[0] * b[2];
	c[2] = a[0] * b[1] - a[1] * b[0];
}

static int unit3(double a[3])
{
	double l = sqrt(dot3(a, a));
	if (l <= 0.0) return 0;
	a[0] /= l; a[1] /= l; a[2] /= l;
	return 1;
}

/* 稜線が室の壁 1 面の上にあるか (両端が同じ壁の平面上) */
static int edge_on_wall(const ga_t *g, const double p0[3], const double p1[3])
{
	const double lo[3] = { g->x0, g->y0, g->z0 };
	const double hi[3] = { g->x1, g->y1, g->z1 };
	int a;
	for (a = 0; a < 3; a++) {
		if (fabs(p0[a] - lo[a]) < GA_DIF_WALLEPS && fabs(p1[a] - lo[a]) < GA_DIF_WALLEPS)
			return 1;
		if (fabs(p0[a] - hi[a]) < GA_DIF_WALLEPS && fabs(p1[a] - hi[a]) < GA_DIF_WALLEPS)
			return 1;
	}
	return 0;
}

/* 稜線 1 本を登録する。nA = 面 A の外向き法線、tA = 稜線から面 A の内側へ
 * 向かう面内の単位ベクトル、psi = 2 面の外向き法線のなす角 (流体側の角は
 * pi + psi)。 */
static int add_edge(ga_t *g, int geom, const double p0[3], const double p1[3],
                    const double nA[3], const double tA[3], double psi, int *cap)
{
	ga_edge_t *e;
	double d[3];
	if (g->nedge >= *cap) {
		int nc = (*cap > 0) ? *cap * 2 : 32;
		ga_edge_t *ne = (ga_edge_t *)realloc(g->edge, (size_t)nc * sizeof(ga_edge_t));
		if (!ne) return 1;
		g->edge = ne;
		*cap = nc;
	}
	e = &g->edge[g->nedge];
	memset(e, 0, sizeof(*e));
	d[0] = p1[0] - p0[0]; d[1] = p1[1] - p0[1]; d[2] = p1[2] - p0[2];
	e->len = sqrt(dot3(d, d));
	if (e->len < 1e-9) return 0;
	e->e[0] = d[0] / e->len; e->e[1] = d[1] / e->len; e->e[2] = d[2] / e->len;
	memcpy(e->p0, p0, sizeof(e->p0));
	memcpy(e->nA, nA, sizeof(e->nA));
	memcpy(e->tA, tA, sizeof(e->tA));
	e->thw = GA_PI + psi;
	e->nu = GA_PI / e->thw;
	e->geom = geom;
	g->nedge++;
	return 0;
}

/* ── 稜線の抽出 (setup から 1 回) ── */
int ga_diffr_prepare(ga_t *g)
{
	int n, cap = 0, nbox = 0, npoly = 0, ncurved = 0, nmat = 0;
	g->nedge = 0;
	g->nedge_wall = 0;
	if (!g->diffraction) return 0;
	for (n = 0; n < g->ngeom; n++) {
		const ga_geom_t *o = &g->geom[n];
		int before = g->nedge;
		if (!o->ok) continue;
		if (o->kind == GA_SOLID_CURVED) { ncurved++; continue; }
		if (o->kind == GA_SOLID_BOX) {
			int a, su, sw;
			nbox++;
			for (a = 0; a < 3; a++) {
				const int u = (a + 1) % 3, w = (a + 2) % 3;
				for (su = 0; su < 2; su++)
					for (sw = 0; sw < 2; sw++) {
						double p0[3], p1[3], nA[3] = { 0, 0, 0 }, tA[3] = { 0, 0, 0 };
						p0[a] = o->lo[a]; p1[a] = o->hi[a];
						p0[u] = p1[u] = su ? o->hi[u] : o->lo[u];
						p0[w] = p1[w] = sw ? o->hi[w] : o->lo[w];
						nA[u] = su ? 1.0 : -1.0;        /* 面 A = u 方向の面 */
						tA[w] = sw ? -1.0 : 1.0;        /* 面 A の内側 (w の反対側) へ */
						if (edge_on_wall(g, p0, p1)) { g->nedge_wall++; continue; }
						if (add_edge(g, n, p0, p1, nA, tA, 0.5 * GA_PI, &cap)) goto oom;
					}
			}
		}
		else {   /* GA_SOLID_POLY : 隣り合う 2 面が共有する辺 */
			int f, k, h, q, scale_ok;
			double sc = 0.0;
			npoly++;
			for (k = 0; k < 3; k++) {
				double s = o->hi[k] - o->lo[k];
				if (s > sc) sc = s;
			}
			scale_ok = (sc > 0.0);
			for (f = 0; f < o->nface; f++) {
				if (o->fnv[f] < 3) continue;
				for (k = 0; k < o->fnv[f]; k++) {
					const double *va = o->fv[f][k];
					const double *vb = o->fv[f][(k + 1) % o->fnv[f]];
					for (h = f + 1; h < o->nface; h++) {
						int ia = -1, ib = -1;
						if (o->fnv[h] < 3) continue;
						for (q = 0; q < o->fnv[h]; q++) {
							const double *vq = o->fv[h][q];
							double da = fabs(vq[0] - va[0]) + fabs(vq[1] - va[1]) + fabs(vq[2] - va[2]);
							double db = fabs(vq[0] - vb[0]) + fabs(vq[1] - vb[1]) + fabs(vq[2] - vb[2]);
							if (scale_ok && da < 1e-9 * sc) ia = q;
							if (scale_ok && db < 1e-9 * sc) ib = q;
						}
						if (ia >= 0 && ib >= 0) {
							double e[3], tA[3], c[3], cn, psi;
							int j;
							cn = dot3(o->fn[f], o->fn[h]);
							if (cn > 1.0) cn = 1.0;
							if (cn < -1.0) cn = -1.0;
							psi = acos(cn);
							if (psi < 1e-6) break;          /* 同一平面 — 稜線ではない */
							e[0] = vb[0] - va[0]; e[1] = vb[1] - va[1]; e[2] = vb[2] - va[2];
							if (!unit3(e)) break;
							cross3(o->fn[f], e, tA);        /* 面 f の面内で稜線に直交 */
							unit3(tA);
							/* 面 f の重心の側を向ける */
							c[0] = c[1] = c[2] = 0.0;
							for (j = 0; j < o->fnv[f]; j++) {
								c[0] += o->fv[f][j][0]; c[1] += o->fv[f][j][1];
								c[2] += o->fv[f][j][2];
							}
							c[0] = c[0] / o->fnv[f] - va[0];
							c[1] = c[1] / o->fnv[f] - va[1];
							c[2] = c[2] / o->fnv[f] - va[2];
							if (dot3(c, tA) < 0.0) { tA[0] = -tA[0]; tA[1] = -tA[1]; tA[2] = -tA[2]; }
							if (edge_on_wall(g, va, vb)) { g->nedge_wall++; break; }
							if (add_edge(g, n, va, vb, o->fn[f], tA, psi, &cap)) goto oom;
							break;
						}
					}
				}
			}
		}
		if (g->nedge > before && o->has_mat) {
			int b;
			for (b = 0; b < GA_NBAND; b++)
				if (o->mat_alpha[b] > 0.0) { nmat++; break; }
		}
	}
	ga_log(g, "diffraction: first-order edge diffraction (Biot-Tolstoy-Medwin, "
	       "rigid wedges) on %d edges (%d box, %d polyhedron obstacles); "
	       "%d edges on room walls skipped (90-degree fluid wedge, no "
	       "diffraction)", g->nedge, nbox, npoly, g->nedge_wall);
	if (ncurved > 0)
		ga_log(g, "warning: diffraction: %d curved obstacle(s) have no "
		       "straight edges and do not diffract (their shadow stays "
		       "geometric)", ncurved);
	if (nmat > 0)
		ga_log(g, "warning: diffraction: %d obstacle(s) have an absorbing "
		       "material, but edge diffraction is computed for rigid faces",
		       nmat);
	ga_log(g, "diffraction: first order only (source -> edge -> receiver); "
	       "edge-edge and reflection-diffraction paths are not included");
	return 0;
oom:
	ga_err(g, "out of memory (diffraction edges)");
	return 1;
}

/* 点 P の稜線ローカル座標 : z (稜線方向)、r (稜線からの距離)、theta (面 A から
 * 流体側に測った角 0..2pi) */
static void edge_local(const ga_edge_t *e, const double P[3], double *z,
                       double *r, double *th)
{
	double d[3], q[3], x, y, a;
	d[0] = P[0] - e->p0[0]; d[1] = P[1] - e->p0[1]; d[2] = P[2] - e->p0[2];
	*z = dot3(d, e->e);
	q[0] = d[0] - *z * e->e[0]; q[1] = d[1] - *z * e->e[1]; q[2] = d[2] - *z * e->e[2];
	*r = sqrt(dot3(q, q));
	x = dot3(q, e->tA);
	y = dot3(q, e->nA);
	a = atan2(y, x);
	if (a < 0.0) a += 2.0 * GA_PI;
	*th = a;
}

/* 1 刻みの寄与を広帯域の作業列へ 3 次ラグランジュで置く */
static void dif_put(ga_t *g, double t, double v, int *nlo, int *nhi)
{
	double x = t * (double)GA_FS, n0d = floor(x), D, h[4];
	int n0, k;
	if (!(x >= 0.0) || x >= (double)g->nsamples) return;
	D = 1.0 + (x - n0d);
	n0 = (int)n0d;
	h[0] = (D - 1.0) * (D - 2.0) * (D - 3.0) / (-6.0);
	h[1] = (D - 0.0) * (D - 2.0) * (D - 3.0) / (2.0);
	h[2] = (D - 0.0) * (D - 1.0) * (D - 3.0) / (-2.0);
	h[3] = (D - 0.0) * (D - 1.0) * (D - 2.0) / (6.0);
	for (k = 0; k < 4; k++) {
		int idx = n0 - 1 + k;
		if (idx < 0 || idx >= g->nsamples) continue;
		g->dif[idx] += v * h[k];
		if (idx < *nlo) *nlo = idx;
		if (idx > *nhi) *nhi = idx;
	}
}

/* 稜線上の点 z (稜線方向の座標) を通る経路の被積分関数 -nu/(16 pi^2) beta/(m l)。
 * m + l も返す。 */
static double btm_kernel(const ga_edge_t *e, double z, double zS, double rS,
                         double thS, double zR, double rR, double thR,
                         double *path)
{
	const double nu = e->nu;
	double A = z - zS, B = z - zR, m, l, ml, P, num, x, eta, sh, beta = 0.0;
	int s1, s2;
	m = sqrt(rS * rS + A * A);
	l = sqrt(rR * rR + B * B);
	*path = m + l;
	ml = m * l;
	P = rS * rR - A * B;
	if (P > 0.0) {
		double q = rS * B + rR * A;
		num = q * q / (ml + P);
	}
	else num = ml - P;
	x = num / (rS * rR);
	eta = log1p(x + sqrt(x * (x + 2.0)));
	sh = sinh(0.5 * nu * eta);
	for (s1 = -1; s1 <= 1; s1 += 2)
		for (s2 = -1; s2 <= 1; s2 += 2) {
			double phi = nu * (GA_PI + s1 * thS + s2 * thR);
			double sp = sin(0.5 * phi);
			double den = 2.0 * sh * sh + 2.0 * sp * sp;
			if (den > 0.0) beta += sin(phi) / den;
		}
	return -nu / (16.0 * GA_PI * GA_PI) * beta / ml;
}

/* 稜線上の点 z が音源・受音点の双方から見えるか (他の障害物による遮蔽と、
 * 点そのものが他の障害物の内側に埋まっていないか) */
static int edge_point_visible(const ga_t *g, const ga_edge_t *e, double z,
                              const double S[3], const double R[3])
{
	double Z[3];
	int n;
	Z[0] = e->p0[0] + z * e->e[0];
	Z[1] = e->p0[1] + z * e->e[1];
	Z[2] = e->p0[2] + z * e->e[2];
	for (n = 0; n < g->ngeom; n++) {
		if (n == e->geom || !g->geom[n].ok) continue;
		if (ga_solid_inside(&g->geom[n], Z[0], Z[1], Z[2])) return 0;
	}
	return !ga_seg_blocked(g, S, Z, e->geom) && !ga_seg_blocked(g, Z, R, e->geom);
}

/* 音源 si -> 受音点 ri の 1 次回折を band[] へ置く */
int ga_diffraction(ga_t *g, int ri, int si, double *band)
{
	const double S[3] = { g->feedpos[3 * si + 0], g->feedpos[3 * si + 1],
	                      g->feedpos[3 * si + 2] };
	const double R[3] = { g->recv[ri].x, g->recv[ri].y, g->recv[ri].z };
	const double sgain = g->srcgain[si], sdelay = g->srcdelay[si];
	const double du = GA_C0 / (8.0 * GA_FS);        /* 2 du = c dt / 4 (1 刻みの経路長の変化の上限) */
	const double *sdir = NULL, *saim = NULL;
	int k, b, nused = 0;

	if (!g->diffraction || g->nedge == 0) return 0;
	if (g->srcdir) {
		const double *a = g->srcdir + (size_t)si * GA_NBAND;
		for (b = 0; b < GA_NBAND; b++)
			if (a[b] < 1.0) { sdir = a; saim = g->srcaim + 3 * si; break; }
	}
	for (k = 0; k < g->nedge; k++) {
		const ga_edge_t *e = &g->edge[k];
		double zS, rS, thS, zR, rR, thR, z0, zc, amp[GA_NBAND];
		int nlo = g->nsamples, nhi = -1, side, any = 0;

		edge_local(e, S, &zS, &rS, &thS);
		edge_local(e, R, &zR, &rR, &thR);
		if (rS < 1e-9 || rR < 1e-9) continue;
		/* 楔の流体側 [0, theta_w] にいない (形状の裏側) — 稜線が見えない */
		if (thS > e->thw + 1e-12 || thR > e->thw + 1e-12) continue;
		if (thS > e->thw) thS = e->thw;
		if (thR > e->thw) thR = e->thw;
		z0 = (zS * rR + zR * rS) / (rS + rR);           /* m + l が最小の点 */

		for (side = -1; side <= 1; side += 2) {
			/* u = |z - z0| の範囲 [ua, ub] (稜線 [0, len] のうち z0 のこちら側) */
			double ua, ub, u;
			if (side < 0) {
				if (z0 <= 0.0) continue;
				ua = (z0 > e->len) ? z0 - e->len : 0.0;
				ub = z0;
			}
			else {
				if (z0 >= e->len) continue;
				ua = (z0 < 0.0) ? -z0 : 0.0;
				ub = e->len - z0;
			}
			if (ub <= ua) continue;
			/* 適応刻み : 頂点からの距離に比例して伸びる (幾何級数 — 頂点の近くの
			 * 鋭い山を解像する) が、1 刻みの経路時間の変化は時間刻みの 1/4 以下 */
			u = ua;
			if (ua == 0.0) {
				/* 最初の刻み [0, umin] */
				double umin = GA_DIF_UMIN * e->len, um, z, path, v;
				if (umin > ub) umin = ub;
				um = 0.5 * umin; z = z0 + side * um;
				v = btm_kernel(e, z, zS, rS, thS, zR, rR, thR, &path);
				if (edge_point_visible(g, e, z, S, R)) {
					dif_put(g, sdelay + path / GA_C0, v * umin, &nlo, &nhi);
					any = 1;
				}
				u = umin;
			}
			while (u < ub) {
				double z = z0 + side * u, A = z - zS, B = z - zR, dp, h, un, um, path, v;
				/* |d(m+l)/dz| = |A/m + B/l| (経路時間の変化率 x c) */
				dp = fabs(A / sqrt(rS * rS + A * A) + B / sqrt(rR * rR + B * B));
				h = GA_DIF_GROW * u;
				if (dp * h > 2.0 * du) h = 2.0 * du / dp;   /* 2 du = c dt / 4 */
				un = (u + h < ub) ? u + h : ub;
				um = 0.5 * (u + un);
				z = z0 + side * um;
				v = btm_kernel(e, z, zS, rS, thS, zR, rR, thR, &path);
				if (sdelay + path / GA_C0 < g->duration &&
				    edge_point_visible(g, e, z, S, R)) {
					dif_put(g, sdelay + path / GA_C0, v * (un - u), &nlo, &nhi);
					any = 1;
				}
				u = un;
			}
		}
		if (!any || nhi < nlo) continue;

		/* バンド別の係数 (頂点 — 稜線内に無ければ近い端 — の経路で評価) :
		 * 音源ゲイン・空気吸収・音源の指向性 */
		zc = (z0 < 0.0) ? 0.0 : (z0 > e->len) ? e->len : z0;
		{
			double Z[3], dS[3], L, ce = 1.0;
			Z[0] = e->p0[0] + zc * e->e[0];
			Z[1] = e->p0[1] + zc * e->e[1];
			Z[2] = e->p0[2] + zc * e->e[2];
			dS[0] = Z[0] - S[0]; dS[1] = Z[1] - S[1]; dS[2] = Z[2] - S[2];
			L = sqrt(dot3(dS, dS));
			if (sdir && L > 0.0) ce = dot3(dS, saim) / L;
			L += sqrt((R[0] - Z[0]) * (R[0] - Z[0]) + (R[1] - Z[1]) * (R[1] - Z[1])
			          + (R[2] - Z[2]) * (R[2] - Z[2]));
			for (b = 0; b < GA_NBAND; b++) {
				amp[b] = sgain * pow(10.0, -g->air_db_m[b] * L / 20.0);
				if (sdir) amp[b] *= sdir[b] + (1.0 - sdir[b]) * ce;
			}
		}
		{
			int nn;
			for (nn = nlo; nn <= nhi; nn++) {
				const double v = g->dif[nn];
				if (v != 0.0)
					for (b = 0; b < GA_NBAND; b++)
						band[(size_t)b * g->nsamples + nn] += amp[b] * v;
				g->dif[nn] = 0.0;
			}
		}
		nused++;
	}
	g->recv[ri].ndiff += nused;
	return 0;
}
