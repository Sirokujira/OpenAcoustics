/* ga_diffr.c — 障害物の稜線からのエッジ回折 (Biot–Tolstoy–Medwin、1 次・2 次)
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
 *   - 1 次の回折 (音源 -> 稜線 -> 受音点) と、稜線の前・後・両方に**室の壁での
 *     鏡面反射を 1 回ずつ**含む経路 (床で反射してから稜線で回折する等)。後者は
 *     音源・受音点を壁で鏡映した像に同じ BTM を使う (展開した直線経路 — 剛な
 *     平面での鏡像の原理そのもの)。反射係数・散乱の抜け (sqrt(1 - s_b))・
 *     角度依存吸音は鏡像法と同じ式を見かけの頂点の経路で評価する。
 *   - 稜線の前・後の鏡面反射は、**別の障害物の平らな面** (直方体・多面体) でも
 *     同じく 1 回ずつ扱う (舞台・反射板で反射してから縁を回る等)。面は有限
 *     なので、反射点が面の中に落ちる稜線の区間 (像を頂点、面を底とする錐と
 *     稜線の交わり — end_range) だけを積分する。その区間の端で反射が途切れる
 *     跳びを補う「反射面の縁 -> 稜線」の回折は別の障害物の間の 2 次回折
 *     (下) で入る。自分の面で反射した音は凸形状の自分の稜線には届かない。
 *   - 2 次の回折 (音源 -> 稜線 -> 稜線 -> 受音点) は acoustic.ga.diffraction_order
 *     = 2 のとき (既定 1)、**同じ障害物の 1 つの面でつながる 2 本の稜線**に
 *     ついて扱う (dif_integrate2 — 衝立・箱を越える / 回り込む経路)。障害物が
 *     接している壁・別の障害物の面では、2 本の稜線の間での鏡面反射も含む。3 次以上は扱わない。
 *   - 別々の障害物の稜線の間 (と、反射をはさんだ同じ障害物の稜線の間) の 2 次
 *     回折は、さらに acoustic.ga.diffraction_between_obstacles = true のとき
 *     (既定 false — 稜線の対が多く計算が重い)。自由空間を渡り、ねじれの位置の
 *     稜線も扱う (dif_integrate_gap)。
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
 *   - 音源・受音点が影の境界に厳密に載る配置 (衝立の上端と同じ高さなど) では、
 *     跳びの半分ずつが打ち消し合うはずの項が 0 になり合計が合わない。ga_synth が
 *     鏡像と回折の両方に、僅かにずらした同じ位置を渡して避ける (ga_nudge)。
 *   - 壁を突き抜けた障害物の稜線は室の中の部分だけを使う。
 *   - 空気吸収と音源の指向性は頂点の経路で評価する (稜線に沿って一定とみなす)。
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ga.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define GA_DIF_GROW    0.04     /* 刻みの伸び率 (頂点からの距離に対する比) */
#define GA_DIF_UMIN    1e-12    /* 対数刻みの最小 (稜線長に対する比) */
#define GA_DIF2_GROW   0.05     /* 2 次回折 : 刻み / 山からの距離 (中点則) */
#define GA_DIF2_WMIN   1e-7     /* 2 次回折 : 山の幅の下限 [m] */
#define GA_DIF_WALLEPS 1e-6     /* 稜線・障害物が室の壁に接しているとみなす距離 [m] */
#define GA_DIF_NBATCH  80       /* dif_spread がまとめて計算する点数の上限 (3 x 24 以上) */
#define GA_DIF_LIFT    1e-5     /* 面に沿う区間の遮蔽を調べるときに面から浮かす距離 [m] */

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

/* 稜線を室の中へ切り詰める (壁を突き抜けた障害物の、室の外の部分は存在しない)。
 * 残りが無い・壁 1 面の上に載っているなら 0 */
static int edge_clip(const ga_t *g, double p0[3], double p1[3])
{
	const double lo[3] = { g->x0, g->y0, g->z0 };
	const double hi[3] = { g->x1, g->y1, g->z1 };
	double t0 = 0.0, t1 = 1.0, d[3], len, q[3];
	int a;
	for (a = 0; a < 3; a++) d[a] = p1[a] - p0[a];
	len = sqrt(dot3(d, d));
	for (a = 0; a < 3; a++) {
		const double l = lo[a], h = hi[a];
		if ((p0[a] < l + GA_DIF_WALLEPS && p1[a] < l + GA_DIF_WALLEPS) ||
		    (p0[a] > h - GA_DIF_WALLEPS && p1[a] > h - GA_DIF_WALLEPS))
			return 0;                          /* 壁の上か外 */
		if (p0[a] < l) t0 = fmax(t0, (l - p0[a]) / d[a]);
		if (p0[a] > h) t0 = fmax(t0, (h - p0[a]) / d[a]);
		if (p1[a] < l) t1 = fmin(t1, (l - p0[a]) / d[a]);
		if (p1[a] > h) t1 = fmin(t1, (h - p0[a]) / d[a]);
	}
	if ((t1 - t0) * len < GA_DIF_WALLEPS) return 0;
	for (a = 0; a < 3; a++) q[a] = p0[a] + t0 * d[a];
	if (t1 < 1.0) for (a = 0; a < 3; a++) p1[a] = p0[a] + t1 * d[a];
	if (t0 > 0.0) memcpy(p0, q, sizeof(q));
	return 1;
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
						if (!edge_clip(g, p0, p1)) { g->nedge_wall++; continue; }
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
							double e[3], tA[3], c[3], pa[3], pb[3], cn, psi;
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
							memcpy(pa, va, sizeof(pa)); memcpy(pb, vb, sizeof(pb));
							if (!edge_clip(g, pa, pb)) { g->nedge_wall++; break; }
							if (add_edge(g, n, pa, pb, o->fn[f], tA, psi, &cap)) goto oom;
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
	       "%d edges on or outside the room walls skipped (90-degree fluid "
	       "wedge, no diffraction)", g->nedge, nbox, npoly, g->nedge_wall);
	if (ncurved > 0)
		ga_log(g, "warning: diffraction: %d curved obstacle(s) have no "
		       "straight edges and do not diffract (their shadow stays "
		       "geometric)", ncurved);
	if (nmat > 0)
		ga_log(g, "warning: diffraction: %d obstacle(s) have an absorbing "
		       "material, but edge diffraction is computed for rigid faces",
		       nmat);
	ga_log(g, "diffraction: order %d, also via one specular reflection on a room "
	       "wall or a flat face of another obstacle before and/or after the "
	       "edge(s) (image source / image receiver)", g->diffraction_order);
	if (g->diffraction_order >= 2) {
		ga_log(g, "diffraction: second order covers edge pairs joined by a face of "
		       "the same obstacle (over / around a screen or box); third or "
		       "higher order is not included");
		if (g->diffraction_gap)
			ga_log(g, "diffraction: second order also across free space between "
			       "different obstacles (and edge - reflecting face - edge)");
		else
			ga_log(g, "diffraction: second order between different obstacles is not "
			       "included (set acoustic.ga.diffraction_between_obstacles = true)");
	}
	else {
		ga_log(g, "diffraction: edge-edge (second-order) paths are not included "
		       "(set acoustic.ga.diffraction_order = 2)");
		if (g->diffraction_gap)
			ga_log(g, "warning: diffraction_between_obstacles needs "
			       "diffraction_order = 2 and has no effect");
	}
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

/* 1 刻みの寄与を広帯域の作業列 dif[nsamples] へ 3 次ラグランジュで置く */
static void dif_put(const ga_t *g, double *dif, double t, double v, int *nlo, int *nhi)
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
		dif[idx] += v * h[k];
		if (idx < *nlo) *nlo = idx;
		if (idx > *nhi) *nhi = idx;
	}
}

/* 楔 1 つの角度だけで決まる定数 (稜線に沿った積分の外で 1 回計算する) */
typedef struct {
	double nu;
	double sn[4];     /* sin(phi) */
	double ds[4];     /* 2 sin^2(phi/2) = 1 - cos(phi) */
	double eps;       /* 山の幅 (eta の単位) = min 2|sin(phi/2)| / nu */
} wedge_t;

static void wedge_set(wedge_t *w, double nu, double thS, double thR)
{
	int s1, s2, k = 0;
	w->nu = nu;
	w->eps = 1e30;
	for (s1 = -1; s1 <= 1; s1 += 2)
		for (s2 = -1; s2 <= 1; s2 += 2) {
			double phi = nu * (GA_PI + s1 * thS + s2 * thR);
			double sp = sin(0.5 * phi);
			w->sn[k] = sin(phi);
			w->ds[k] = 2.0 * sp * sp;
			if (2.0 * fabs(sp) / nu < w->eps) w->eps = 2.0 * fabs(sp) / nu;
			k++;
		}
}

/* 稜線上の点 z での beta。両端までの距離 m, l も返す。 */
static double wedge_beta(const wedge_t *w, double z, double zS, double rS,
                         double zR, double rR, double *m, double *l)
{
	double A = z - zS, B = z - zR, ml, P, num, x, eta, sh, beta = 0.0;
	int k;
	*m = sqrt(rS * rS + A * A);
	*l = sqrt(rR * rR + B * B);
	ml = *m * *l;
	P = rS * rR - A * B;
	if (P > 0.0) {
		double q = rS * B + rR * A;
		num = q * q / (ml + P);
	}
	else num = ml - P;
	x = num / (rS * rR);
	eta = log1p(x + sqrt(x * (x + 2.0)));
	sh = sinh(0.5 * w->nu * eta);
	for (k = 0; k < 4; k++) {
		double den = 2.0 * sh * sh + w->ds[k];
		if (den > 0.0) beta += w->sn[k] / den;
	}
	return beta;
}

/* 稜線上の点 z を通る 1 次の経路の被積分関数 -nu/(16 pi^2) beta/(m l)。
 * m + l も返す。 */
static double btm_kernel(const wedge_t *w, double z, double zS, double rS,
                         double zR, double rR, double *path)
{
	double m, l, beta = wedge_beta(w, z, zS, rS, zR, rR, &m, &l);
	*path = m + l;
	return -w->nu / (16.0 * GA_PI * GA_PI) * beta / (m * l);
}

/* 回折経路の端の「変種」: 実の音源 (受音点) か、平らな反射面 surf[ref] による
 * 鏡像。鏡像は「その面で 1 回鏡面反射してから稜線へ向かう (稜線から来て 1 回
 * 反射して受音点に届く)」経路を表す。室の壁 (ref < GA_NWALL) は直方体の
 * 6 面なので、室内の 2 点を結ぶ展開直線の反射点は必ずその壁の矩形の内側に
 * 落ちる。障害物の面は有限なので、稜線の区間 [zlo, zhi] に限る。 */
typedef struct {
	double p[3];      /* 実の点 (ref < 0) または鏡像 */
	double real[3];   /* 実の点 */
	int    ref;       /* -1 = 反射なし / 反射する面 surf[] の添字 (0..5 = 室の壁) */
	double zlo, zhi;  /* 稜線のうち反射点が面の中に落ちる区間 (end_range) */
} dif_end_t;

/* ベクトル d の面 s による鏡映 (方向だけ) */
static void dir_mirror(const ga_surf_t *s, double d[3])
{
	if (s->axis >= 0) d[s->axis] = -d[s->axis];
	else {
		double h = 2.0 * dot3(d, s->n);
		d[0] -= h * s->n[0]; d[1] -= h * s->n[1]; d[2] -= h * s->n[2];
	}
}

/* 線分 P -> Q が面 s の平面を横切る点 X (無ければ 0) */
static int plane_cross(const ga_surf_t *s, const double P[3], const double Q[3],
                       double X[3])
{
	double t, den;
	if (s->axis >= 0) {
		den = Q[s->axis] - P[s->axis];
		if (fabs(den) < 1e-15) return 0;
		t = (s->coord - P[s->axis]) / den;
	}
	else {
		den = dot3(Q, s->n) - dot3(P, s->n);
		if (fabs(den) < 1e-15) return 0;
		t = (s->dpl - dot3(P, s->n)) / den;
	}
	if (!(t > 0.0 && t < 1.0)) return 0;
	X[0] = P[0] + t * (Q[0] - P[0]);
	X[1] = P[1] + t * (Q[1] - P[1]);
	X[2] = P[2] + t * (Q[2] - P[2]);
	if (s->axis >= 0) X[s->axis] = s->coord;
	return 1;
}

/* 稜線上の点 Z と端 v を結ぶ実経路が遮られないか。鏡像なら展開直線と面の
 * 交点 X を求め、実の区間 (実の点 -> X) と (X -> Z) を調べる。実の点側の
 * 区間は自分の障害物にも遮られうる (壁と障害物の間を通る経路) ので全障害物、
 * Z に接する区間は自分の凸形状を除く (楔の流体側からの経路は遮られない)。 */
static int end_visible(const ga_t *g, const ga_edge_t *e, const double Z[3],
                       const dif_end_t *v)
{
	double X[3];
	if (v->ref < 0) return !ga_seg_blocked(g, v->real, Z, e->geom);
	if (!plane_cross(&g->surf[v->ref], v->p, Z, X)) return 0;
	return !ga_seg_blocked(g, v->real, X, -1) && !ga_seg_blocked(g, X, Z, e->geom);
}

/* 反射面 (障害物の面) の頂点。戻り値は頂点数 */
static int surf_verts(const ga_surf_t *s, double v[4][3])
{
	int i;
	if (s->axis < 0) {
		memcpy(v, s->v, sizeof(s->v));
		return s->nv;
	}
	for (i = 0; i < 4; i++) {
		v[i][s->axis] = s->coord;
		v[i][(s->axis + 1) % 3] = (i == 1 || i == 2) ? s->hi[0] : s->lo[0];
		v[i][(s->axis + 2) % 3] = (i >= 2) ? s->hi[1] : s->lo[1];
	}
	return 4;
}

/* 稜線 e の点 z の 1 次関数 f0 + (f1 - f0) z / len が 0 以上の区間に [lo, hi] を
 * 絞る */
static void range_clip(double f0, double f1, double len, double *lo, double *hi)
{
	if (f0 < 0.0 && f1 < 0.0) { *lo = 1.0; *hi = 0.0; return; }
	if (f0 < 0.0) *lo = fmax(*lo, len * f0 / (f0 - f1));
	else if (f1 < 0.0) *hi = fmin(*hi, len * f0 / (f0 - f1));
}

/* 端 v が稜線 e を照らしうるか。障害物の面での反射なら、反射点が面の中に
 * 落ちる稜線の区間 [zlo, zhi] を求める : 像 p を頂点、面の多角形を底とする錐の
 * 側面 (辺ごとの平面) と、面の表側の半空間で稜線を切る。空なら 0。 */
static int end_range(const ga_t *g, const ga_edge_t *e, dif_end_t *v)
{
	const ga_surf_t *s;
	double V[4][3], c[3] = { 0, 0, 0 }, q[2][3];
	int i, k, n;
	v->zlo = -1.0;
	v->zhi = e->len + 1.0;
	if (v->ref < GA_NWALL) return 1;
	s = &g->surf[v->ref];
	if (s->geom == e->geom) return 0;       /* 凸形状の自分の面からは届かない */
	n = surf_verts(s, V);
	for (i = 0; i < n; i++)
		for (k = 0; k < 3; k++) c[k] += V[i][k] / n;
	for (k = 0; k < 3; k++) {
		q[0][k] = e->p0[k] - v->p[k];
		q[1][k] = q[0][k] + e->len * e->e[k];
		c[k] -= v->p[k];
	}
	v->zlo = 0.0;
	v->zhi = e->len;
	{
		double a[3], b[3];
		for (k = 0; k < 3; k++) { a[k] = q[0][k] + v->p[k]; b[k] = q[1][k] + v->p[k]; }
		range_clip(ga_surf_front(s, a), ga_surf_front(s, b), e->len, &v->zlo, &v->zhi);
	}
	for (i = 0; i < n && v->zlo < v->zhi; i++) {
		double a[3], b[3], m[3], sg;
		for (k = 0; k < 3; k++) {
			a[k] = V[i][k] - v->p[k];
			b[k] = V[(i + 1) % n][k] - v->p[k];
		}
		cross3(a, b, m);
		sg = (dot3(m, c) < 0.0) ? -1.0 : 1.0;
		range_clip(sg * dot3(m, q[0]), sg * dot3(m, q[1]), e->len, &v->zlo, &v->zhi);
	}
	return v->zhi - v->zlo > 1e-9;
}

/* 稜線 e の点 Z が他の障害物の内側に埋まっていないか */
static int edge_open(const ga_t *g, const ga_edge_t *e, const double Z[3])
{
	int n;
	for (n = 0; n < g->ngeom; n++) {
		if (n == e->geom || !g->geom[n].ok) continue;
		if (ga_solid_inside(&g->geom[n], Z[0], Z[1], Z[2])) return 0;
	}
	return 1;
}

/* 稜線上の点 z が音源・受音点の双方から見えるか (反射面の範囲、他の障害物に
 * よる遮蔽、点そのものが他の障害物の内側に埋まっていないか) */
static int edge_point_visible(const ga_t *g, const ga_edge_t *e, double z,
                              const dif_end_t *S, const dif_end_t *R)
{
	double Z[3];
	if (z < S->zlo || z > S->zhi || z < R->zlo || z > R->zhi) return 0;
	Z[0] = e->p0[0] + z * e->e[0];
	Z[1] = e->p0[1] + z * e->e[1];
	Z[2] = e->p0[2] + z * e->e[2];
	return edge_open(g, e, Z) && end_visible(g, e, Z, S) && end_visible(g, e, Z, R);
}

/* 鏡面反射 1 回のバンド別係数 (鏡像法と同じ : 反射係数 x sqrt(1 - s_b))。
 * 入射角は見かけの頂点 Z を通る展開直線で評価する。 */
static void end_factor(const ga_t *g, const dif_end_t *v, const double Z[3],
                       double *fac)
{
	int b;
	if (v->ref < 0) {
		for (b = 0; b < GA_NBAND; b++) fac[b] = 1.0;
		return;
	}
	{
		const ga_surf_t *s = &g->surf[v->ref];
		double d[3], l, ct;
		d[0] = Z[0] - v->p[0]; d[1] = Z[1] - v->p[1]; d[2] = Z[2] - v->p[2];
		l = sqrt(dot3(d, d));
		ct = (l > 0.0) ? fabs((s->axis >= 0) ? d[s->axis] : dot3(d, s->n)) / l : 1.0;
		for (b = 0; b < GA_NBAND; b++)
			fac[b] = ga_surf_refl(g, s, b, ct) * sqrt(1.0 - s->scatter[b]);
	}
}

/* 面 surf[w] での鏡面反射が残るか (吸音 100 % / 完全拡散でない) */
static int surf_live(const ga_t *g, int w)
{
	const ga_surf_t *s = &g->surf[w];
	int b;
	for (b = 0; b < GA_NBAND; b++)
		if ((g->angle_dep || s->refl[b] != 0.0) && s->scatter[b] < 1.0) return 1;
	return 0;
}

/* 端の変種の一覧 : 実の点 + 鏡面反射が 0 でない面 (室の壁と、点が表側にある
 * 障害物の平らな面) ごとの鏡像。out は 1 + nsurf 個ぶん */
static int make_ends(const ga_t *g, const double P[3], dif_end_t *out)
{
	int n = 0, w;
	memcpy(out[n].p, P, sizeof(out[n].p));
	memcpy(out[n].real, P, sizeof(out[n].real));
	out[n].ref = -1;
	n++;
	for (w = 0; w < g->nsurf; w++) {
		const ga_surf_t *s = &g->surf[w];
		if (w >= GA_NWALL && (!s->img || ga_surf_front(s, P) <= 1e-9)) continue;
		if (!surf_live(g, w)) continue;
		ga_surf_mirror(s, P, out[n].p);
		memcpy(out[n].real, P, sizeof(out[n].real));
		out[n].ref = w;
		n++;
	}
	return n;
}

/* 端の一覧のうち稜線 e を照らしうるものを live に写す */
static int live_ends(const ga_t *g, const ga_edge_t *e, const dif_end_t *all, int n,
                     dif_end_t *live)
{
	int i, m = 0;
	for (i = 0; i < n; i++) {
		live[m] = all[i];
		if (end_range(g, e, &live[m])) m++;
	}
	return m;
}

/* 稜線 e の 1 本の経路族 (端の変種 Sv -> 稜線 -> Rv) を作業列に積分する。
 * 何か置いたら 1。見かけの頂点の位置を *zc に返す。 */
static int dif_integrate(const ga_t *g, double *dif, const ga_edge_t *e, const dif_end_t *Sv,
                         const dif_end_t *Rv, double sdelay, int *nlo, int *nhi,
                         double *zc)
{
	const double du = GA_C0 / (8.0 * GA_FS);        /* 2 du = c dt / 4 (1 刻みの経路長の変化の上限) */
	double zS, rS, thS, zR, rR, thR, z0;
	wedge_t wg;
	int side, any = 0;

	edge_local(e, Sv->p, &zS, &rS, &thS);
	edge_local(e, Rv->p, &zR, &rR, &thR);
	if (rS < 1e-9 || rR < 1e-9) return 0;
	/* 楔の流体側 [0, theta_w] にいない (形状の裏側) — 稜線が見えない */
	if (thS > e->thw + 1e-12 || thR > e->thw + 1e-12) return 0;
	if (thS > e->thw) thS = e->thw;
	if (thR > e->thw) thR = e->thw;
	wedge_set(&wg, e->nu, thS, thR);
	z0 = (zS * rR + zR * rS) / (rS + rR);           /* m + l が最小の点 */
	*zc = (z0 < 0.0) ? 0.0 : (z0 > e->len) ? e->len : z0;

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
			v = btm_kernel(&wg, z, zS, rS, zR, rR, &path);
			if (edge_point_visible(g, e, z, Sv, Rv)) {
				dif_put(g, dif, sdelay + path / GA_C0, v * umin, nlo, nhi);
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
			v = btm_kernel(&wg, z, zS, rS, zR, rR, &path);
			if (sdelay + path / GA_C0 < g->duration &&
			    edge_point_visible(g, e, z, Sv, Rv)) {
				dif_put(g, dif, sdelay + path / GA_C0, v * (un - u), nlo, nhi);
				any = 1;
			}
			u = un;
		}
	}
	return any;
}

static void edge_point(const ga_edge_t *e, double z, double Z[3])
{
	Z[0] = e->p0[0] + z * e->e[0];
	Z[1] = e->p0[1] + z * e->e[1];
	Z[2] = e->p0[2] + z * e->e[2];
}

/* ── 2 次回折 (稜線 -> 面に沿って -> 稜線) ─────────────────────────── */

/* 稜線 o の点 s (始点からの距離) を稜線 e のローカル座標で表した 1 次式
 * z = z0 + dz s, r = r0 + dr s。o が e の面 (theta = 0 か theta_w) の上にある
 * ときだけ 1 を返し、その角を *th に入れる。 */
typedef struct { double z0, dz, r0, dr; } dif_line_t;

static int edge_on_face(const ga_edge_t *e, const ga_edge_t *o, dif_line_t *ln,
                        double *th)
{
	double z[2], r[2], t, P[3];
	const double tol = 1e-7;
	int k, seen = 0;
	*th = -1.0;
	for (k = 0; k < 2; k++) {
		double f;
		edge_point(o, k ? o->len : 0.0, P);
		edge_local(e, P, &z[k], &r[k], &t);
		if (r[k] < 1e-9) { r[k] = 0.0; continue; }     /* 共有する頂点 */
		if (t < tol || t > 2.0 * GA_PI - tol) f = 0.0;
		else if (fabs(t - e->thw) < tol) f = e->thw;
		else return 0;
		if (seen && f != *th) return 0;
		*th = f;
		seen = 1;
	}
	if (!seen) return 0;                               /* 同じ直線上 */
	ln->z0 = z[0]; ln->dz = (z[1] - z[0]) / o->len;
	ln->r0 = r[0]; ln->dr = (r[1] - r[0]) / o->len;
	return 1;
}

/* 刻みを細かくする中心 (位置 c のまわりの幅 w)。刻み = GROW2 x sqrt(w^2 + 距離^2)
 * の最小値 */
typedef struct { double c[16], w[16]; int n; } dif_grid_t;

static void grid_add(dif_grid_t *q, double c, double w, double wmin)
{
	q->c[q->n] = c;
	q->w[q->n] = (w > wmin) ? w : wmin;
	q->n++;
}

static double grid_step(const dif_grid_t *q, double x)
{
	double h2 = 1e30;
	int k;
	for (k = 0; k < q->n; k++) {
		double d = x - q->c[k], v = q->w[k] * q->w[k] + d * d;
		if (v < h2) h2 = v;
	}
	return GA_DIF2_GROW * sqrt(h2);
}

static double clamp01(double x, double len)
{
	return (x < 0.0) ? 0.0 : (x > len) ? len : x;
}

/* 幅 hi >= lo の 2 つの箱の畳み込み (面積 1 の台形) の累積分布。分岐を選択で
 * 書いてあるのはベクトル化のため (lo = 0 では half = top なので 0 除算の枝は
 * 選ばれない) */
static double trap_cdf(double x, double hi, double lo)
{
	double half = 0.5 * (hi + lo), top = 0.5 * (hi - lo), d = fabs(x);
	double c1 = d / hi, c2 = 0.5 - 0.5 * (half - d) * (half - d) / (hi * lo);
	double c = (d <= top) ? c1 : c2;
	c = (d >= half) ? 0.5 : c;
	return (x < 0.0) ? 0.5 - c : 0.5 + c;
}

/* 1 マス (h1 x h2) の寄与 v を時刻 t のまわりに配る。経路時間はマスの中で
 * ほぼ 1 次式なので、到達時刻の分布は幅 a, b (各方向の変化量) の 2 つの箱の
 * 畳み込み = 台形になり、隣のマスの台形と隙間なくつながる。さらに大きい方の
 * 幅の箱で均して隣と重ね、マスごとの値の段差が高域の雑音になるのを防ぐ
 * (どれも対称で面積 1 なので、総和と平均到達時刻は変わらない)。 */
static void dif_spread(const ga_t *g, double *dif, double t, double a, double b, double v,
                       int *nlo, int *nhi)
{
	double hi = (a > b) ? a : b, lo = (a > b) ? b : a;
	double half = hi + 0.5 * lo, wid = 2.0 * half * GA_FS, sum = 0.0;
	int n, k, pass;
	if (wid < 0.7) { dif_put(g, dif, t, v, nlo, nhi); return; }
	n = (int)ceil((wid > 24.0) ? wid : 3.0 * wid);
	if (n <= GA_DIF_NBATCH && (t - half) * GA_FS >= 2.0 &&
	    (t + half) * GA_FS < (double)(g->nsamples - 3)) {
		/* 2 次回折の計算時間の大半を占めるので、重みと分数遅延の係数をまとめて
		 * 計算する。演算と足し込みの順序は下の一般の場合 (dif_put を 1 点ずつ)
		 * と同じで、結果はビット一致する */
		double w[GA_DIF_NBATCH], h0[GA_DIF_NBATCH], h1[GA_DIF_NBATCH];
		double h2[GA_DIF_NBATCH], h3[GA_DIF_NBATCH];
		int i0[GA_DIF_NBATCH];
		for (k = 0; k < n; k++) {
			double d = half * (2.0 * (k + 0.5) / n - 1.0);
			double x = (t + d) * (double)GA_FS, D;
			int m = (int)x;                /* x > 0 なので floor と同じ */
			D = 1.0 + (x - (double)m);
			w[k] = trap_cdf(d + 0.5 * hi, hi, lo) - trap_cdf(d - 0.5 * hi, hi, lo);
			i0[k] = m - 1;
			h0[k] = (D - 1.0) * (D - 2.0) * (D - 3.0) / (-6.0);
			h1[k] = (D - 0.0) * (D - 2.0) * (D - 3.0) / (2.0);
			h2[k] = (D - 0.0) * (D - 1.0) * (D - 3.0) / (-2.0);
			h3[k] = (D - 0.0) * (D - 1.0) * (D - 2.0) / (6.0);
		}
		for (k = 0; k < n; k++) sum += w[k];
		for (k = 0; k < n; k++) {
			double *q = dif + i0[k];
			double u = v * w[k] / sum;
			q[0] += u * h0[k]; q[1] += u * h1[k];
			q[2] += u * h2[k]; q[3] += u * h3[k];
		}
		if (i0[0] < *nlo) *nlo = i0[0];
		if (i0[n - 1] + 3 > *nhi) *nhi = i0[n - 1] + 3;
		return;
	}
	for (pass = 0; pass < 2; pass++)
		for (k = 0; k < n; k++) {
			double d = half * (2.0 * (k + 0.5) / n - 1.0);
			double w = trap_cdf(d + 0.5 * hi, hi, lo) - trap_cdf(d - 0.5 * hi, hi, lo);
			if (pass == 0) sum += w;
			else dif_put(g, dif, t + d, v * w / sum, nlo, nhi);
		}
}

/* 稜線の間の距離 m2 が外側の刻み h1 より短い所では、被積分関数は「相手の稜線の
 * 最も近い点」に沿った細い尾根になり、z1 が 1 マス動くと山も一緒に動く。経路時間の
 * z1 方向の変化は z2 を固定してではなく、尾根に沿って (z2 を最も近い点と一緒に
 * 動かして) 測る。戻り値はその割合 : 刻みが細かい所 (m2 >> h1) では 0。これが
 * 無いと、薄い衝立の回折の裾が刻みごとの段差でぎざぎざになる。 */
static double ridge_shift(double h1, double m2)
{
	return h1 * h1 / (h1 * h1 + m2 * m2);
}

/* 稜線を面 surf[w] で鏡映する (位置・方向・角度の基準をすべて鏡映するので、鏡映した
 * 点のローカル座標は元の点の元の稜線に対する座標と同じ) */
static void edge_mirror(const ga_t *g, const ga_edge_t *e, int w, ga_edge_t *o)
{
	const ga_surf_t *s = &g->surf[w];
	*o = *e;
	ga_surf_mirror(s, e->p0, o->p0);
	dir_mirror(s, o->e);
	dir_mirror(s, o->nA);
	dir_mirror(s, o->tA);
}

/* 2 本の稜線の間の区間 Z1 -> Z2 が通るか。mid >= 0 なら面 surf[mid] (障害物が接している壁か、別の障害物の面) で 1 回反射する :
 * 面に沿った波なので、反射点 X もその障害物の面の上 (壁に接した縁) に
 * なければならない。面の上に載った別の障害物は区間と底面を共有するだけなので、
 * 区間を面から法線 nf の向きに僅かに浮かせて調べる (浮かせないと素通りする)。 */
static int mid_visible(const ga_t *g, const ga_edge_t *e, int mid, const double nf[3],
                       const double Y1[3], const double Y2[3])
{
	double Z1[3], Z2[3];
	const ga_geom_t *o = &g->geom[e->geom];
	const ga_surf_t *s;
	double X[3], q[3], d1, d2, t;
	int k;
	for (k = 0; k < 3; k++) {
		Z1[k] = Y1[k] + GA_DIF_LIFT * nf[k];
		Z2[k] = Y2[k] + GA_DIF_LIFT * nf[k];
	}
	if (mid < 0) return !ga_seg_blocked(g, Z1, Z2, e->geom);
	s = &g->surf[mid];
	d1 = ga_surf_front(s, Z1); d2 = ga_surf_front(s, Z2);
	if (d1 < 0.0 || d2 < 0.0) return 0;
	if (d1 + d2 < 1e-12) return 0;
	t = d1 / (d1 + d2);
	for (k = 0; k < 3; k++) X[k] = Z1[k] + t * (Z2[k] - Z1[k]);
	if (s->axis >= 0) X[s->axis] = s->coord;
	if (mid >= GA_NWALL && !ga_surf_contains(s, X)) return 0;
	for (k = 0; k < 3; k++)        /* 境界の丸めを避けて僅かに内側で判定 */
		q[k] = X[k] - 2.0 * GA_DIF_LIFT * nf[k]
		     + 1e-6 * (0.5 * (o->lo[k] + o->hi[k]) - X[k]);
	return ga_solid_inside(o, q[0], q[1], q[2]) &&
	       !ga_seg_blocked(g, Z1, X, e->geom) && !ga_seg_blocked(g, X, Z2, e->geom);
}

/* 経路 Sv -> 稜線 e1 -> (面 mid で反射 ->) 稜線 e2 -> Rv を作業列に積分する。何か置いたら 1。
 * 最短経路の通過点を *z1c, *z2c に返す。mid >= 0 (床に立てた衝立の側面を回る
 * 経路など) では e2 と受音点側を面で鏡映して展開する : e2 と Rv の関係は
 * 変わらず、e1 と e2 の位置関係だけが変わる。
 *   h = (1/2) nu1 nu2 / (64 pi^3) int int beta1 beta2 / (m1 m2 m3)
 *                                  delta(t - (m1 + m2 + m3)/c) dz1 dz2
 * (1 次の核 -nu/(4 pi) beta/(m l) を 2 回掛け、振幅規約の 1/(4 pi) を掛ける)。
 * 1/2 は、e1 から e2 へ剛な面に沿って伝わる波が面での反射を既に含む
 * (圧力が 2 倍) ので、e2 への入射波としては半分になるため。 */
static int dif_integrate2(const ga_t *g, double *dif, const ga_edge_t *e1, const ga_edge_t *e2, int mid,
                          const dif_end_t *Sv, const dif_end_t *Rv, double sdelay,
                          int *nlo, int *nhi, double *z1c, double *z2c)
{
	const double coef = 0.5 * e1->nu * e2->nu / (64.0 * GA_PI * GA_PI * GA_PI);
	ga_edge_t em;            /* 展開した e2 */
	dif_line_t o2, o1;       /* o2 : e2 の点を e1 の座標で、o1 : e1 の点を e2 の座標で */
	double zS, rS, thS, zR, rR, thR, th12, th21, a1, a2, x, nf[3];
	wedge_t wa, wb;
	dif_grid_t out;
	int k, any = 0;

	em = *e2;
	if (mid >= 0) edge_mirror(g, e2, mid, &em);
	edge_local(e1, Sv->p, &zS, &rS, &thS);
	edge_local(e2, Rv->p, &zR, &rR, &thR);
	if (rS < 1e-9 || rR < 1e-9) return 0;
	if (thS > e1->thw + 1e-12 || thR > e2->thw + 1e-12) return 0;
	if (!edge_on_face(e1, &em, &o2, &th12) || !edge_on_face(&em, e1, &o1, &th21))
		return 0;
	if (thS > e1->thw) thS = e1->thw;
	if (thR > e2->thw) thR = e2->thw;
	/* e1 と e2 をつなぐ面の外向き法線 (e1 の面 A か、theta_w 側の面 B) */
	for (k = 0; k < 3; k++)
		nf[k] = (th12 == 0.0) ? e1->nA[k]
		      : sin(e1->thw) * e1->tA[k] - cos(e1->thw) * e1->nA[k];
	wedge_set(&wa, e1->nu, thS, th12);
	wedge_set(&wb, e2->nu, th21, thR);
	/* 影の境界に近い (山が鋭い) 方の端を内側の積分に置く : 内側の山の上では
	 * 経路長が z2 について極小で、z1 方向の変化量がそのまま時間幅になる。
	 * 応答は端の入れ替えについて対称 (相反性) なので、入れ替えて計算する */
	if (wa.eps < wb.eps)
		return dif_integrate2(g, dif, e2, e1, mid, Rv, Sv, sdelay, nlo, nhi, z2c, z1c);

	/* 最短経路 (経路長は (z1, z2) の凸関数 — 交互に最小化) */
	a1 = 0.5 * e1->len; a2 = 0.5 * e2->len;
	for (k = 0; k < 500; k++) {
		double z = o2.z0 + o2.dz * a2, r = o2.r0 + o2.dr * a2, n1, n2;
		n1 = clamp01((zS * r + z * rS) / (rS + r), e1->len);
		z = o1.z0 + o1.dz * n1; r = o1.r0 + o1.dr * n1;
		n2 = clamp01((z * rR + zR * r) / (rR + r), e2->len);
		if (fabs(n1 - a1) + fabs(n2 - a2) < 1e-12) { a1 = n1; a2 = n2; break; }
		a1 = n1; a2 = n2;
	}
	*z1c = a1; *z2c = a2;

	/* 外側 (z1) の刻み : 最短経路の点 (2 本の山が交わる)、音源の足、e2 の両端 */
	out.n = 0;
	{
		double rE = o2.r0 + o2.dr * a2, rF = o1.r0 + o1.dr * a1, w1, w2;
		w1 = wa.eps * rS * rE / (rS + rE + 1e-300);
		w2 = wb.eps * rF * rR / (rF + rR);
		grid_add(&out, a1, (w1 < w2) ? w1 : w2, GA_DIF2_WMIN);
		grid_add(&out, zS, rS, GA_DIF2_WMIN);
		grid_add(&out, o2.z0, o2.r0, 1e-3);
		grid_add(&out, o2.z0 + o2.dz * e2->len, o2.r0 + o2.dr * e2->len, 1e-3);
	}
	for (x = 0.0; e1->len - x > 1e-12; ) {
		double h1 = grid_step(&out, x), z1, zF, rF, Z1[3], y, m1p;
		dif_grid_t in;
		if (x + h1 > e1->len) h1 = e1->len - x;
		z1 = x + 0.5 * h1;
		x += h1;
		edge_point(e1, z1, Z1);
		if (z1 < Sv->zlo || z1 > Sv->zhi) continue;
		if (!edge_open(g, e1, Z1) || !end_visible(g, e1, Z1, Sv)) continue;
		zF = o1.z0 + o1.dz * z1; rF = o1.r0 + o1.dr * z1;
		if (rF < 1e-12) continue;
		m1p = (z1 - zS) / sqrt(rS * rS + (z1 - zS) * (z1 - zS));
		/* 内側 (z2) の刻み : beta2 の山、beta1 の山、z1 と受音点の足 */
		in.n = 0;
		grid_add(&in, (zF * rR + zR * rF) / (rF + rR),
		         wb.eps * rF * rR / (rF + rR), GA_DIF2_WMIN);
		{
			double den = rS * o2.dz - o2.dr * (z1 - zS);
			if (fabs(den) > 1e-12) {
				double c = (rS * (z1 - o2.z0) + o2.r0 * (z1 - zS)) / den;
				double rE = o2.r0 + o2.dr * c;
				if (rE > 0.0) grid_add(&in, c, wa.eps * rS * rE / fabs(den), GA_DIF2_WMIN);
			}
		}
		grid_add(&in, zF, rF, GA_DIF2_WMIN);
		grid_add(&in, zR, rR, GA_DIF2_WMIN);
		for (y = 0.0; e2->len - y > 1e-12; ) {
			double h2 = grid_step(&in, y), Z2[3], z2, zE, rE;
			double m1, m2, m2b, m3, b1, b2, t, d1, d2;
			if (y + h2 > e2->len) h2 = e2->len - y;
			z2 = y + 0.5 * h2;
			y += h2;
			zE = o2.z0 + o2.dz * z2; rE = o2.r0 + o2.dr * z2;
			if (rE < 1e-12 || z2 < Rv->zlo || z2 > Rv->zhi) continue;
			edge_point(e2, z2, Z2);
			if (!edge_open(g, e2, Z2) || !end_visible(g, e2, Z2, Rv) ||
			    !mid_visible(g, e1, mid, nf, Z1, Z2))
				continue;
			b1 = wedge_beta(&wa, z1, zS, rS, zE, rE, &m1, &m2);
			b2 = wedge_beta(&wb, z2, zF, rF, zR, rR, &m2b, &m3);
			t = sdelay + (m1 + m2 + m3) / GA_C0;
			if (t >= g->duration) continue;
			/* 経路時間の z1, z2 方向の変化量 (マスの幅ぶん) */
			d1 = m1p + (z1 - zE) / m2;
			d2 = (z2 - zF) / m2 + (z2 - zR) / m3;
			dif_spread(g, dif, t,
			           fabs(d1 + ridge_shift(h1, m2) * o1.dz * d2) * h1 / GA_C0,
			           fabs(d2) * h2 / GA_C0,
			           coef * b1 * b2 / (m1 * m2 * m3) * h1 * h2, nlo, nhi);
			any = 1;
		}
	}
	return any;
}

/* ── 自由空間を渡る 2 次回折 (別々の障害物の稜線の間) ────────────────── */

/* 稜線 o の点 s を稜線 e のローカル直交座標 (tA, nA, e) で表した 1 次式 */
typedef struct { double x0, dx, y0, dy, z0, dz; } dif_skew_t;

static void skew_set(const ga_edge_t *e, const ga_edge_t *o, dif_skew_t *q)
{
	double d[3];
	int k;
	for (k = 0; k < 3; k++) d[k] = o->p0[k] - e->p0[k];
	q->x0 = dot3(d, e->tA); q->dx = dot3(o->e, e->tA);
	q->y0 = dot3(d, e->nA); q->dy = dot3(o->e, e->nA);
	q->z0 = dot3(d, e->e);  q->dz = dot3(o->e, e->e);
	/* 平行・直交の向きの丸めの残りを消す (軸平行の箱どうしで厳密に 0) */
	if (fabs(q->dx) < 1e-14) q->dx = 0.0;
	if (fabs(q->dy) < 1e-14) q->dy = 0.0;
	if (fabs(q->dz) < 1e-14) q->dz = 0.0;
}

/* 点 s での稜線からの距離 r・稜線方向の座標 z・角 theta。楔の剛体側 (または
 * 稜線の上) なら 0。面の延長に載る (かすめる) なら *graze = 1 */
static int skew_at(const dif_skew_t *q, double thw, double s, double *r, double *z,
                   double *th, int *graze)
{
	const double tol = 1e-9;
	double x = q->x0 + s * q->dx, y = q->y0 + s * q->dy, a;
	*r = sqrt(x * x + y * y);
	*z = q->z0 + s * q->dz;
	if (*r < 1e-9) return 0;
	a = atan2(y, x);
	if (a < -tol) a += 2.0 * GA_PI;
	if (a > thw + tol) return 0;
	*graze = (a < tol || a > thw - tol);
	if (a < 0.0) a = 0.0;
	if (a > thw) a = thw;
	*th = a;
	return 1;
}

/* 稜線 o が全部、稜線 e の楔の剛体側 (凸の角) にあるか */
static int skew_behind(const dif_skew_t *q, double thw, double len)
{
	double r, z, th;
	int gz;
	return !skew_at(q, thw, 0.0, &r, &z, &th, &gz) && r >= 1e-9 &&
	       !skew_at(q, thw, len, &r, &z, &th, &gz) && r >= 1e-9;
}

/* 端の角 th0 に対する影・反射の境界の平面 (稜線 e を含む) が稜線 o と交わる点。
 * out に入れて個数を返す */
static int skew_bounds(const dif_skew_t *q, double thw, double len, double th0,
                       double out[4])
{
	const double b[4] = { th0 + GA_PI, th0 - GA_PI, GA_PI - th0,
	                      2.0 * thw - GA_PI - th0 };
	int k, n = 0;
	for (k = 0; k < 4; k++) {
		double c, s, den, u;
		if (b[k] < 0.0 || b[k] > thw) continue;
		c = cos(b[k]); s = sin(b[k]);
		den = q->dx * s - q->dy * c;
		if (fabs(den) < 1e-9) continue;       /* 平行 : 交わらない */
		u = -(q->x0 * s - q->y0 * c) / den;
		if (u < 0.0 || u > len) continue;
		if ((q->x0 + u * q->dx) * c + (q->y0 + u * q->dy) * s <= 0.0) continue;
		out[n++] = u;
	}
	return n;
}

/* 障害物 a, b を除く遮蔽 */
static int gap_blocked(const ga_t *g, const double P[3], const double Q[3], int a, int b)
{
	int k;
	for (k = 0; k < g->ngeom; k++)
		if (k != a && k != b && ga_seg_hits(g, k, P, Q)) return 1;
	return 0;
}

/* e1 の点 Z1 -> (面 mid で反射 ->) e2 の点 Z2 が通るか。Z2m は展開した (鏡映した)
 * Z2。楔の剛体側でないことは呼び出し側で確かめてあるので、区間の端が載る
 * 障害物はその区間を遮らない (凸形状) */
static int gap_visible(const ga_t *g, const ga_edge_t *e1, const ga_edge_t *e2, int mid,
                       const double Z1[3], const double Z2[3], const double Z2m[3])
{
	const ga_surf_t *s;
	double X[3];
	if (mid < 0) return !gap_blocked(g, Z1, Z2, e1->geom, e2->geom);
	s = &g->surf[mid];
	if (!plane_cross(s, Z1, Z2m, X)) return 0;
	if (mid >= GA_NWALL && !ga_surf_contains(s, X)) return 0;
	return !gap_blocked(g, Z1, X, e1->geom, e1->geom) &&
	       !gap_blocked(g, X, Z2, e2->geom, e2->geom);
}

/* 経路 Sv -> 稜線 e1 -> 自由空間 (面 mid で反射) -> 稜線 e2 -> Rv の積分。
 *   h = nu1 nu2 / (64 pi^3) int int beta1 beta2 / (m1 m2 m3) delta(...) dz1 dz2
 * dif_integrate2 と同じ核だが、面に沿わないので 1/2 が無い。e1, e2 はねじれの
 * 位置にあってよい : e1 から見た Z2 の角は z2 だけ、e2 から見た Z1 の角は z1
 * だけの関数なので、楔の定数は外側で beta2 のぶん、内側で beta1 のぶんを
 * 作り直す。
 * Z1 -> Z2 が片方の障害物の面の延長に厳密に載る (同じ高さの箱の上面など)
 * ときは、その面をかすめて通る波なので 1/2 を掛ける : 面の側にずれると全部
 * 遮られ、離れると全部通る境界の上で、値は両側の平均になる。 */
static int dif_integrate_gap(const ga_t *g, double *dif, const ga_edge_t *e1,
                             const ga_edge_t *e2, int mid, const dif_end_t *Sv,
                             const dif_end_t *Rv, double sdelay, int *nlo, int *nhi,
                             double *z1c, double *z2c, int swapped)
{
	const double coef = e1->nu * e2->nu / (64.0 * GA_PI * GA_PI * GA_PI);
	ga_edge_t em;
	dif_skew_t o2, o1;        /* o2 : e2 の点を e1 の座標で、o1 : e1 の点を e2 の座標で */
	double zS, rS, thS, zR, rR, thR, a1, a2, x, bd[4];
	double r, z, th;
	int k, n, gz, any = 0, par;
	dif_grid_t out;
	wedge_t wa, wb;

	edge_local(e1, Sv->p, &zS, &rS, &thS);
	edge_local(e2, Rv->p, &zR, &rR, &thR);
	if (rS < 1e-9 || rR < 1e-9) return 0;
	if (thS > e1->thw + 1e-12 || thR > e2->thw + 1e-12) return 0;
	if (thS > e1->thw) thS = e1->thw;
	if (thR > e2->thw) thR = e2->thw;
	em = *e2;
	if (mid >= 0) edge_mirror(g, e2, mid, &em);
	skew_set(e1, &em, &o2);
	skew_set(&em, e1, &o1);
	if (skew_behind(&o2, e1->thw, e2->len) || skew_behind(&o1, e2->thw, e1->len)) return 0;
	par = (o2.dx == 0.0 && o2.dy == 0.0);

	/* 最短経路 (交互に最小化) */
	a1 = 0.5 * e1->len; a2 = 0.5 * e2->len;
	for (k = 0; k < 500; k++) {
		double n1, n2, X, Y;
		X = o2.x0 + a2 * o2.dx; Y = o2.y0 + a2 * o2.dy; r = sqrt(X * X + Y * Y);
		z = o2.z0 + a2 * o2.dz;
		n1 = clamp01((zS * r + z * rS) / (rS + r), e1->len);
		X = o1.x0 + n1 * o1.dx; Y = o1.y0 + n1 * o1.dy; r = sqrt(X * X + Y * Y);
		z = o1.z0 + n1 * o1.dz;
		n2 = clamp01((z * rR + zR * r) / (rR + r), e2->len);
		if (fabs(n1 - a1) + fabs(n2 - a2) < 1e-12) { a1 = n1; a2 = n2; break; }
		a1 = n1; a2 = n2;
	}
	*z1c = a1; *z2c = a2;
	{       /* 最短でも計算時間の外なら積分しない */
		double Z1[3], Z2[3], d1[3], d2[3], d3[3];
		edge_point(e1, a1, Z1);
		edge_point(&em, a2, Z2);
		for (k = 0; k < 3; k++) { d1[k] = Z1[k] - Sv->p[k]; d2[k] = Z2[k] - Z1[k]; }
		edge_point(e2, a2, Z2);
		for (k = 0; k < 3; k++) d3[k] = Z2[k] - Rv->p[k];
		if (sdelay + 0.999 * (sqrt(dot3(d1, d1)) + sqrt(dot3(d2, d2)) + sqrt(dot3(d3, d3)))
		    / GA_C0 >= g->duration)
			return 0;
	}
	wa.eps = wb.eps = 1e30;
	if (skew_at(&o2, e1->thw, a2, &r, &z, &th, &gz)) {
		wedge_set(&wa, e1->nu, thS, th);
		wa.eps *= rS * r / (rS + r);
	}
	if (skew_at(&o1, e2->thw, a1, &r, &z, &th, &gz)) {
		wedge_set(&wb, e2->nu, th, thR);
		wb.eps *= rR * r / (rR + r);
	}
	/* 山の鋭い方を内側に (dif_integrate2 と同じ)。決まらないとき (最短経路の点が
	 * 楔の剛体側) は稜線の番号順にして、音源・受音点の入れ替えで計算が変わらない
	 * ようにする。鏡映は対合なので mid は同じ */
	if (!swapped && (wa.eps < wb.eps || (wa.eps == wb.eps && e1 > e2)))
		return dif_integrate_gap(g, dif, e2, e1, mid, Rv, Sv, sdelay, nlo, nhi,
		                         z2c, z1c, 1);

	/* 外側の刻み : 最短経路の点、音源の足、e2 の両端と最接近点、影・反射の境界の
	 * 平面が稜線と交わる点 (そこで山の幅が 0 になる) */
	out.n = 0;
	grid_add(&out, a1, (wa.eps < wb.eps) ? wa.eps : wb.eps, GA_DIF2_WMIN);
	grid_add(&out, zS, rS, GA_DIF2_WMIN);
	for (k = 0; k < 2; k++) {
		double u = k ? e2->len : 0.0, X = o2.x0 + u * o2.dx, Y = o2.y0 + u * o2.dy;
		grid_add(&out, o2.z0 + u * o2.dz, sqrt(X * X + Y * Y), 1e-3);
	}
	if (!par) {
		double q = o2.dx * o2.dx + o2.dy * o2.dy, X, Y;
		double u = clamp01(-(o2.x0 * o2.dx + o2.y0 * o2.dy) / q, e2->len);
		X = o2.x0 + u * o2.dx; Y = o2.y0 + u * o2.dy;
		grid_add(&out, o2.z0 + u * o2.dz, sqrt(X * X + Y * Y), 1e-3);
		n = skew_bounds(&o2, e1->thw, e2->len, thS, bd);
		for (k = 0; k < n; k++) {
			X = o2.x0 + bd[k] * o2.dx; Y = o2.y0 + bd[k] * o2.dy; r = sqrt(X * X + Y * Y);
			z = (zS * r + (o2.z0 + bd[k] * o2.dz) * rS) / (rS + r);
			if (z >= 0.0 && z <= e1->len) grid_add(&out, z, GA_DIF2_WMIN, GA_DIF2_WMIN);
		}
		n = skew_bounds(&o1, e2->thw, e1->len, thR, bd);
		for (k = 0; k < n; k++) grid_add(&out, bd[k], GA_DIF2_WMIN, GA_DIF2_WMIN);
	}

	for (x = 0.0; e1->len - x > 1e-12; ) {
		double h1 = grid_step(&out, x), z1, zF, rF, thF, Z1[3], y, m1p, kz;
		int g1;
		dif_grid_t in;
		if (x + h1 > e1->len) h1 = e1->len - x;
		z1 = x + 0.5 * h1;
		x += h1;
		if (z1 < Sv->zlo || z1 > Sv->zhi) continue;
		if (!skew_at(&o1, e2->thw, z1, &rF, &zF, &thF, &g1)) continue;
		edge_point(e1, z1, Z1);
		if (!edge_open(g, e1, Z1) || !end_visible(g, e1, Z1, Sv)) continue;
		wedge_set(&wb, e2->nu, thF, thR);
		m1p = (z1 - zS) / sqrt(rS * rS + (z1 - zS) * (z1 - zS));
		in.n = 0;
		grid_add(&in, (zF * rR + zR * rF) / (rF + rR), wb.eps * rF * rR / (rF + rR),
		         GA_DIF2_WMIN);
		grid_add(&in, zF, rF, GA_DIF2_WMIN);
		grid_add(&in, zR, rR, GA_DIF2_WMIN);
		/* beta1 の山 : 展開すると一直線になる z2 = (zE - z1) = kz rE の根 */
		kz = (z1 - zS) / rS;
		{
			double c0 = o2.z0 - z1, A = o2.dz * o2.dz - kz * kz * (o2.dx * o2.dx + o2.dy * o2.dy);
			double B = 2.0 * (c0 * o2.dz - kz * kz * (o2.x0 * o2.dx + o2.y0 * o2.dy));
			double C = c0 * c0 - kz * kz * (o2.x0 * o2.x0 + o2.y0 * o2.y0), root[2];
			n = 0;
			if (fabs(A) < 1e-14) { if (fabs(B) > 1e-14) root[n++] = -C / B; }
			else {
				double D = B * B - 4.0 * A * C;
				if (D > -1e-12 * B * B) {
					double sq = sqrt((D > 0.0) ? D : 0.0);
					double qq = -0.5 * (B + ((B < 0.0) ? -sq : sq));
					root[n++] = qq / A;
					if (fabs(qq) > 1e-300) root[n++] = C / qq;
				}
			}
			for (k = 0; k < n; k++) {
				double u = clamp01(root[k], e2->len), X, Y, den;
				if (!skew_at(&o2, e1->thw, u, &r, &z, &th, &gz)) continue;
				if ((o2.z0 + root[k] * o2.dz - z1) * kz < -1e-12) continue;
				X = o2.x0 + u * o2.dx; Y = o2.y0 + u * o2.dy;
				/* eta の z2 方向の傾き : |dz - kz dr| / (r sqrt(1 + kz^2)) */
				den = fabs(o2.dz - kz * (X * o2.dx + Y * o2.dy) / r)
				    / (r * sqrt(1.0 + kz * kz));
				if (den < 1e-6) den = 1e-6;
				wedge_set(&wa, e1->nu, thS, th);
				grid_add(&in, root[k], wa.eps / den, GA_DIF2_WMIN);
			}
		}
		if (par && skew_at(&o2, e1->thw, 0.0, &r, &z, &th, &gz))
			wedge_set(&wa, e1->nu, thS, th);
		for (y = 0.0; e2->len - y > 1e-12; ) {
			double h2 = grid_step(&in, y), Z2[3], Z2m[3], z2, zE, rE, thE;
			double m1, m2, m2b, m3, b1, b2, t, v, d1, d2;
			int g2;
			if (y + h2 > e2->len) h2 = e2->len - y;
			z2 = y + 0.5 * h2;
			y += h2;
			if (z2 < Rv->zlo || z2 > Rv->zhi) continue;
			if (!skew_at(&o2, e1->thw, z2, &rE, &zE, &thE, &g2)) continue;
			edge_point(e2, z2, Z2);
			if (mid >= 0) edge_point(&em, z2, Z2m);
			if (!edge_open(g, e2, Z2) || !end_visible(g, e2, Z2, Rv) ||
			    !gap_visible(g, e1, e2, mid, Z1, Z2, Z2m))
				continue;
			if (!par) wedge_set(&wa, e1->nu, thS, thE);
			b1 = wedge_beta(&wa, z1, zS, rS, zE, rE, &m1, &m2);
			b2 = wedge_beta(&wb, z2, zF, rF, zR, rR, &m2b, &m3);
			t = sdelay + (m1 + m2 + m3) / GA_C0;
			if (t >= g->duration) continue;
			v = coef * b1 * b2 / (m1 * m2 * m3) * h1 * h2;
			if (g1) v *= 0.5;
			if (g2) v *= 0.5;
			d1 = m1p + (z1 - zE) / m2;
			d2 = (z2 - zF) / m2 + (z2 - zR) / m3;
			dif_spread(g, dif, t,
			           fabs(d1 + ridge_shift(h1, m2) * o1.dz * d2) * h1 / GA_C0,
			           fabs(d2) * h2 / GA_C0, v, nlo, nhi);
			any = 1;
		}
	}
	return any;
}

/* 1 本の経路族の波形 x[0..nhi-nlo] (先頭が標本 nlo) を band[] へ足す。バンド別の係数は最短経路の
 * 通過点 (Z1 = 音源側、Z2 = 受音点側の稜線の点) と展開した経路長 L で評価する :
 * 音源ゲイン・空気吸収・鏡面反射・音源の指向性 (実の音源から最初の点 —
 * 反射点か稜線 — への方向) */
static void dif_flush(ga_t *g, int si, double *band, const dif_end_t *Sv,
                      const dif_end_t *Rv, const double Z1[3], const double Z2[3],
                      int mid, const double *x, int nlo, int nhi)
{
	const double *sdir = NULL, *saim = NULL;
	double amp[GA_NBAND], fS[GA_NBAND], fR[GA_NBAND], fM[GA_NBAND];
	double dS[3], dR[3], d12[3], L, ce = 1.0;
	int b, nn;
	if (g->srcdir) {
		const double *a = g->srcdir + (size_t)si * GA_NBAND;
		for (b = 0; b < GA_NBAND; b++)
			if (a[b] < 1.0) { sdir = a; saim = g->srcaim + 3 * si; break; }
	}
	dS[0] = Z1[0] - Sv->p[0]; dS[1] = Z1[1] - Sv->p[1]; dS[2] = Z1[2] - Sv->p[2];
	dR[0] = Rv->p[0] - Z2[0]; dR[1] = Rv->p[1] - Z2[1]; dR[2] = Rv->p[2] - Z2[2];
	L = sqrt(dot3(dS, dS)) + sqrt(dot3(dR, dR));
	{       /* 稜線の間 (1 次なら Z1 = Z2 で 0)。面 mid で反射するなら展開した長さ */
		dif_end_t m;
		memcpy(m.p, Z1, sizeof(m.p));
		m.ref = mid;
		if (mid >= 0) ga_surf_mirror(&g->surf[mid], Z1, m.p);
		d12[0] = Z2[0] - m.p[0]; d12[1] = Z2[1] - m.p[1]; d12[2] = Z2[2] - m.p[2];
		L += sqrt(dot3(d12, d12));
		end_factor(g, &m, Z2, fM);
	}
	if (sdir) {
		double d0[3], l0;
		memcpy(d0, dS, sizeof(d0));
		if (Sv->ref >= 0)        /* 鏡像 : 最初の区間は鏡映した方向 */
			dir_mirror(&g->surf[Sv->ref], d0);
		l0 = sqrt(dot3(d0, d0));
		if (l0 > 0.0) ce = dot3(d0, saim) / l0;
	}
	end_factor(g, Sv, Z1, fS);
	end_factor(g, Rv, Z2, fR);
	for (b = 0; b < GA_NBAND; b++) {
		amp[b] = g->srcgain[si] * fS[b] * fR[b] * fM[b]
		       * pow(10.0, -g->air_db_m[b] * L / 20.0);
		if (sdir) amp[b] *= sdir[b] + (1.0 - sdir[b]) * ce;
	}
	for (nn = nlo; nn <= nhi; nn++) {
		const double v = x[nn - nlo];
		if (v != 0.0)
			for (b = 0; b < GA_NBAND; b++)
				band[(size_t)b * g->nsamples + nn] += amp[b] * v;
	}
}

/* 稜線の間の反射に使う面 : 障害物 geom が接して (突き抜けて) いる壁か別の
 * 障害物の平らな面で、鏡面反射が残るもの。ここでは外接箱で粗く絞り、反射点が
 * 両方の面の上にあるかは mid_visible が点ごとに調べる */
static int mid_live(const ga_t *g, int geom, int w)
{
	const ga_geom_t *o = &g->geom[geom];
	const ga_surf_t *s = &g->surf[w];
	double V[4][3], fmin_ = 1e30, fmax_ = -1e30;
	int a, i, n;
	if (w < GA_NWALL) {
		a = s->axis;
		if ((w & 1) ? (o->hi[a] < s->coord - GA_DIF_WALLEPS)
		            : (o->lo[a] > s->coord + GA_DIF_WALLEPS))
			return 0;
		return surf_live(g, w);
	}
	if (s->geom == geom || !s->img) return 0;
	for (i = 0; i < 8; i++) {          /* 平面が外接箱に掛かるか */
		double c[3], f;
		c[0] = (i & 1) ? o->hi[0] : o->lo[0];
		c[1] = (i & 2) ? o->hi[1] : o->lo[1];
		c[2] = (i & 4) ? o->hi[2] : o->lo[2];
		f = ga_surf_front(s, c);
		if (f < fmin_) fmin_ = f;
		if (f > fmax_) fmax_ = f;
	}
	if (fmin_ > GA_DIF_WALLEPS || fmax_ < GA_DIF_WALLEPS) return 0;
	n = surf_verts(s, V);              /* 面の外接箱と重なるか */
	for (a = 0; a < 3; a++) {
		double l = V[0][a], h = V[0][a];
		for (i = 1; i < n; i++) {
			if (V[i][a] < l) l = V[i][a];
			if (V[i][a] > h) h = V[i][a];
		}
		if (l > o->hi[a] + GA_DIF_WALLEPS || h < o->lo[a] - GA_DIF_WALLEPS) return 0;
	}
	return surf_live(g, w);
}

/* 稜線 e1 -> (面 mid ->) e2 が自由空間を渡る経路になりうるか。同じ障害物の
 * 稜線は反射をはさむときだけ (はさまなければ凸形状の面に沿うか中を通る)。面に
 * 沿う経路は dif_integrate2 が数えるので除く */
static int gap_live(const ga_t *g, const ga_edge_t *e1, const ga_edge_t *e2, int mid)
{
	ga_edge_t em = *e2;
	dif_skew_t q;
	if (mid < 0) {
		if (e1->geom == e2->geom) return 0;
	}
	else {
		const ga_surf_t *s = &g->surf[mid];
		double P[3];
		int k, f1 = 0, f2 = 0;
		dif_line_t ln;
		double th;
		/* 自分の面では反射しない (凸形状の稜線から自分の面へは面に沿うだけ) */
		if (!s->img || !surf_live(g, mid)) return 0;
		if (s->geom >= 0 && (s->geom == e1->geom || s->geom == e2->geom)) return 0;
		for (k = 0; k < 2; k++) {
			edge_point(e1, k ? e1->len : 0.0, P);
			if (ga_surf_front(s, P) > 1e-9) f1 = 1;
			edge_point(e2, k ? e2->len : 0.0, P);
			if (ga_surf_front(s, P) > 1e-9) f2 = 1;
		}
		if (!f1 || !f2) return 0;
		edge_mirror(g, e2, mid, &em);
		/* 障害物がその面に接していて面どうしがつながる対は dif_integrate2 の担当 */
		if (e1->geom == e2->geom && mid_live(g, e1->geom, mid) &&
		    edge_on_face(e1, &em, &ln, &th) && edge_on_face(&em, e1, &ln, &th))
			return 0;
	}
	skew_set(e1, &em, &q);
	if (skew_behind(&q, e1->thw, e2->len)) return 0;
	skew_set(&em, e1, &q);
	return !skew_behind(&q, e2->thw, e1->len);
}

/* 積分 1 本ぶんの仕事 (経路族) と結果 */
typedef struct {
	const ga_edge_t *e1, *e2;   /* e2 = NULL なら 1 次 */
	int       mid;              /* 稜線の間で反射する面 (-1 = なし) */
	int       gap;              /* 1 = 自由空間を渡る 2 次回折 (dif_integrate_gap) */
	dif_end_t Sv, Rv;
	int       nlo, nhi;         /* 結果の標本の範囲 (nhi < nlo = 何も届かない) */
	double    z1, z2;           /* 最短経路の通過点 */
	double   *x;                /* 波形 [nlo..nhi] */
	int       oom;
} dif_task_t;

#define GA_DIF_BATCH 256        /* 一度に積分して保持する経路族の数 */

int ga_dif_threads(void)
{
#ifdef _OPENMP
	int n = omp_get_max_threads();
	return (n > 0) ? n : 1;
#else
	return 1;
#endif
}

/* 1 本積分し、作業列から結果の範囲だけを写し取って作業列を 0 に戻す */
static void task_run(const ga_t *g, double *dif, double sdelay, dif_task_t *k)
{
	int hit;
	k->nlo = g->nsamples; k->nhi = -1;
	k->z1 = k->z2 = 0.0;
	k->x = NULL; k->oom = 0;
	if (k->gap)
		hit = dif_integrate_gap(g, dif, k->e1, k->e2, k->mid, &k->Sv, &k->Rv, sdelay,
		                        &k->nlo, &k->nhi, &k->z1, &k->z2, 0);
	else if (k->e2)
		hit = dif_integrate2(g, dif, k->e1, k->e2, k->mid, &k->Sv, &k->Rv, sdelay,
		                     &k->nlo, &k->nhi, &k->z1, &k->z2);
	else
		hit = dif_integrate(g, dif, k->e1, &k->Sv, &k->Rv, sdelay,
		                    &k->nlo, &k->nhi, &k->z1);
	if (k->nhi < k->nlo) return;
	if (hit) {
		size_t nb = (size_t)(k->nhi - k->nlo + 1) * sizeof(double);
		k->x = (double *)malloc(nb);
		if (k->x) memcpy(k->x, dif + k->nlo, nb);
		else k->oom = 1;
	}
	memset(dif + k->nlo, 0, (size_t)(k->nhi - k->nlo + 1) * sizeof(double));
}

/* たまった仕事 task[0..n-1] を積分し、band[] へ足す。
 *
 * 積分だけを並列にする : 仕事ごとの積分は他と独立で、スレッドごとの作業列
 * (g->dif + スレッド番号 x nsamples) に書き、結果を仕事ごとに分けて保持する。
 * band[] への足し込みは 1 スレッドで仕事の番号順に行うので、浮動小数点の
 * 加算の順序はスレッド数や割り当てに依らず、結果はビット一致する
 * (リダクションを使わない — 検証 F)。 */
static int tasks_flush(ga_t *g, int ri, int si, double *band, dif_task_t *task, int n)
{
	const double sdelay = g->srcdelay[si];
	int i, oom = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
	for (i = 0; i < n; i++) {
		int th = 0;
#ifdef _OPENMP
		th = omp_get_thread_num();
#endif
		task_run(g, g->dif + (size_t)th * g->nsamples, sdelay, &task[i]);
	}
	for (i = 0; i < n; i++) {
		const dif_task_t *k = &task[i];
		double Z1[3], Z2[3];
		if (k->oom) oom = 1;
		if (!k->x) continue;
		if (!oom) {
			edge_point(k->e1, k->z1, Z1);
			if (k->e2) edge_point(k->e2, k->z2, Z2);
			else memcpy(Z2, Z1, sizeof(Z2));
			dif_flush(g, si, band, &k->Sv, &k->Rv, Z1, Z2, k->mid, k->x, k->nlo, k->nhi);
			if (k->gap) g->recv[ri].ndiff_gap++;
			else if (k->e2) g->recv[ri].ndiff2++;
			else {
				g->recv[ri].ndiff++;
				if (k->Sv.ref >= 0 || k->Rv.ref >= 0) g->recv[ri].ndiff_refl++;
			}
		}
		free(k->x);
	}
	if (oom) ga_err(g, "out of memory (diffraction waveforms)");
	return oom;
}

/* 音源 si -> 受音点 ri の回折 (1 次、diffraction_order = 2 なら 2 次も。
 * 反射を含む経路も) を band[] へ置く */
int ga_diffraction(ga_t *g, int ri, int si, double *band)
{
	const double S[3] = { g->feedpos[3 * si + 0], g->feedpos[3 * si + 1],
	                      g->feedpos[3 * si + 2] };
	const double R[3] = { g->recv[ri].x, g->recv[ri].y, g->recv[ri].z };
	dif_end_t *buf, *as, *ar, *sv, *rv;
	dif_task_t *task;
	int k, k2, i, j, nas, nar, ns, nr, nt = 0, rc = 0;

	if (!g->diffraction || g->nedge == 0) return 0;
	buf = (dif_end_t *)malloc(4 * ((size_t)g->nsurf + 1) * sizeof(dif_end_t));
	task = (dif_task_t *)malloc(GA_DIF_BATCH * sizeof(dif_task_t));
	if (!buf || !task) {
		ga_err(g, "out of memory (diffraction image points)");
		free(buf);
		free(task);
		return 1;
	}
	as = buf; ar = as + g->nsurf + 1; sv = ar + g->nsurf + 1; rv = sv + g->nsurf + 1;
	nas = make_ends(g, S, as);
	nar = make_ends(g, R, ar);
	for (k = 0; k < g->nedge && !rc; k++) {
		const ga_edge_t *e = &g->edge[k];
		ns = live_ends(g, e, as, nas, sv);
		nr = live_ends(g, e, ar, nar, rv);
		for (i = 0; i < ns; i++)
			for (j = 0; j < nr && !rc; j++) {
				dif_task_t *q = &task[nt];
				if (fmin(sv[i].zhi, rv[j].zhi) <= fmax(sv[i].zlo, rv[j].zlo)) continue;
				q->e1 = e; q->e2 = NULL; q->mid = -1; q->gap = 0;
				q->Sv = sv[i]; q->Rv = rv[j];
				if (++nt == GA_DIF_BATCH) {
					rc = tasks_flush(g, ri, si, band, task, nt);
					nt = 0;
				}
			}
	}
	for (k = 0; k < g->nedge && g->diffraction_order >= 2 && !rc; k++) {
		const ga_edge_t *e1 = &g->edge[k];
		ns = live_ends(g, e1, as, nas, sv);
		for (k2 = 0; k2 < g->nedge; k2++) {
			const ga_edge_t *e2 = &g->edge[k2];
			int mid;
			if (k == k2 || e1->geom != e2->geom) continue;
			nr = live_ends(g, e2, ar, nar, rv);
			for (mid = -1; mid < g->nsurf; mid++) {
				if (mid >= 0 && !mid_live(g, e1->geom, mid)) continue;
				for (i = 0; i < ns; i++)
					for (j = 0; j < nr && !rc; j++) {
						dif_task_t *q = &task[nt];
						q->e1 = e1; q->e2 = e2; q->mid = mid; q->gap = 0;
						q->Sv = sv[i]; q->Rv = rv[j];
						if (++nt == GA_DIF_BATCH) {
							rc = tasks_flush(g, ri, si, band, task, nt);
							nt = 0;
						}
					}
			}
		}
	}
	for (k = 0; k < g->nedge && g->diffraction_order >= 2 && g->diffraction_gap && !rc; k++) {
		const ga_edge_t *e1 = &g->edge[k];
		ns = live_ends(g, e1, as, nas, sv);
		for (k2 = 0; k2 < g->nedge; k2++) {
			const ga_edge_t *e2 = &g->edge[k2];
			int mid;
			/* k == k2 もありうる : 稜線 -> 床など -> 同じ稜線 (mid >= 0) */
			nr = live_ends(g, e2, ar, nar, rv);
			for (mid = -1; mid < g->nsurf; mid++) {
				if (!gap_live(g, e1, e2, mid)) continue;
				for (i = 0; i < ns; i++)
					for (j = 0; j < nr && !rc; j++) {
						dif_task_t *q = &task[nt];
						q->e1 = e1; q->e2 = e2; q->mid = mid; q->gap = 1;
						q->Sv = sv[i]; q->Rv = rv[j];
						if (++nt == GA_DIF_BATCH) {
							rc = tasks_flush(g, ri, si, band, task, nt);
							nt = 0;
						}
					}
			}
		}
	}
	if (!rc && nt > 0) rc = tasks_flush(g, ri, si, band, task, nt);
	free(buf);
	free(task);
	return rc;
}
