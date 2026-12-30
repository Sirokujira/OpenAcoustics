/* ga_diffr.c — 障害物と室 (三角形メッシュ) の稜線からのエッジ回折 (Biot–Tolstoy–Medwin、1 次〜4 次)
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
 *     接している壁・別の障害物の面では、2 本の稜線の間での鏡面反射も含む。
 *   - 3 次・4 次 (diffraction_order = 3 / 4) は平行な稜線の鎖だけ (chain_run)。5 次
 *     以上と、平行でない稜線の 3 次以上は扱わない。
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
 *   - 三角形メッシュの室 (ga_mesh.c) の稜線 (L 字の角・張り出しの縁) は、
 *     acoustic.ga.diffraction_room_edges = true のときだけ回折する (既定 false = 影は
 *     鋭く切れたまま — log に warning)。edge[] では geom = -1。壁での反射を含む経路は
 *     平らな面だけで、曲面の部位 (smooth) は含まない。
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
#define GA_DIF_ROOMTOL 2e-5     /* 室の稜線 : 同じ平面に載るとみなすずれ (メッシュの丸め) [m] */
#define GA_DIF_ROOMLIFT 1e-4    /* 室の稜線 : 面に沿う区間を面から浮かす距離 [m] */
#define GA_DIF_NSEG    64       /* メッシュの室で 1 本の稜線が分かれる区間の数の上限 */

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

/* 2 本の稜線が平行か。3 次・4 次の回折は平行な稜線の鎖だけを扱う */
static int edge_parallel(const ga_edge_t *e1, const ga_edge_t *e2)
{
	double c[3];
	cross3(e1->e, e2->e, c);
	return dot3(c, c) <= 1e-18;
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

/* 稜線を室の中の部分だけに切って登録する。メッシュの室では、凹んだ壁をまたぐ稜線が
 * 複数の区間に分かれることがある。0 = 成功 */
static int add_clipped(ga_t *g, int geom, const double a[3], const double b[3],
                       const double nA[3], const double tA[3], double psi, int *cap)
{
	double p0[3], p1[3], seg[2 * GA_DIF_NSEG];
	int i, k, n;
	if (!g->mesh) {
		memcpy(p0, a, sizeof(p0)); memcpy(p1, b, sizeof(p1));
		if (!edge_clip(g, p0, p1)) { g->nedge_wall++; return 0; }
		return add_edge(g, geom, p0, p1, nA, tA, psi, cap);
	}
	n = ga_mesh_clip(g->mesh, a, b, GA_DIF_WALLEPS, seg, GA_DIF_NSEG, &g->nedge_wall);
	if (n < 0) return 1;
	for (i = 0; i < n; i++) {
		for (k = 0; k < 3; k++) {
			p0[k] = a[k] + seg[2 * i] * (b[k] - a[k]);
			p1[k] = a[k] + seg[2 * i + 1] * (b[k] - a[k]);
		}
		if (add_edge(g, geom, p0, p1, nA, tA, psi, cap)) return 1;
	}
	return 0;
}

/* 楔の面 (side 0 = 面 A、1 = 流体側の角 theta_w の面 B) の外向き法線 */
static void wedge_normal(const ga_edge_t *e, int side, double n[3])
{
	int k;
	for (k = 0; k < 3; k++)
		n[k] = side ? sin(e->thw) * e->tA[k] - cos(e->thw) * e->nA[k] : e->nA[k];
}

/* 面 A (side = 0) か B の幅 wd を、面の頂点 v まで広げる */
static void face_width(ga_edge_t *e, int side, const double v[3])
{
	double w = 0.0;
	int k;
	for (k = 0; k < 3; k++) {
		const double t = side ? cos(e->thw) * e->tA[k] + sin(e->thw) * e->nA[k] : e->tA[k];
		w += (v[k] - e->p0[k]) * t;
	}
	if (w > e->wd[side]) e->wd[side] = w;
}

/* 線分 p0 .. p0 + len e が、点 P を通る法線 n の平面に載るか */
static int line_on_plane(const ga_edge_t *e, const double P[3], const double n[3], double tol)
{
	double d[3], h;
	int k;
	for (k = 0; k < 3; k++) d[k] = e->p0[k] - P[k];
	h = dot3(d, n);
	return fabs(h) <= tol && fabs(h + e->len * dot3(e->e, n)) <= tol;
}

/* 三角形メッシュの室の稜線を登録する (障害物の稜線の後ろ)。座標の丸めでわずかに
 * 平行からずれた稜線は、先に登録した稜線の向きにそろえる (ずれは GA_DIF_ROOMTOL
 * まで。3 次以上は平行な稜線だけを扱うため)。面ごとに、同じ平面に載る他の稜線の
 * 一覧も作る (面に沿う経路が面の切れ目を渡るかを見る) */
static int add_room_edges(ga_t *g, int *cap, int *nodd, int *nbad)
{
	ga_ridge_t *r = NULL;
	int n = 0, i, j, k, s, nco = 0, ccap = 0;
	const int first = g->nedge;
	if (ga_mesh_ridges(g->mesh, &r, &n, nodd, nbad)) return 1;
	for (i = 0; i < n; i++) {
		double d[3], tA[3], c = dot3(r[i].nA, r[i].nB);
		ga_edge_t *e;
		const int before = g->nedge;
		for (k = 0; k < 3; k++) d[k] = r[i].p1[k] - r[i].p0[k];
		cross3(r[i].nA, d, tA);
		unit3(tA);
		if (add_edge(g, -1, r[i].p0, r[i].p1, r[i].nA, tA,
		             acos((c > 1.0) ? 1.0 : (c < -1.0) ? -1.0 : c), cap)) {
			free(r);
			return 1;
		}
		if (g->nedge == before) continue;
		e = &g->edge[before];
		e->tol = GA_DIF_ROOMTOL;
		e->sf[0] = g->mesh->surf[r[i].tA];
		e->sf[1] = g->mesh->surf[r[i].tB];
		for (s = 0; s < 2; s++) {      /* 平らな面は組の全部、曲面は隣の三角形だけ */
			const ga_mesh_t *m = g->mesh;
			const int gr = s ? r[i].gB : r[i].gA, tr = s ? r[i].tB : r[i].tA;
			const int k0 = (gr >= 0) ? m->gstart[gr] : 0, k1 = (gr >= 0) ? m->gstart[gr + 1] : 1;
			for (j = 3 * k0; j < 3 * k1; j++) {
				const int t = (gr >= 0) ? m->gtri[j / 3] : tr;
				face_width(e, s, m->v + 3 * (size_t)m->t[3 * (size_t)t + j % 3]);
			}
		}
		for (j = 0; j < before; j++) {
			const ga_edge_t *o = &g->edge[j];
			const double q = dot3(e->e, o->e);
			double x[3];
			cross3(e->e, o->e, x);
			if (sqrt(dot3(x, x)) * e->len > GA_DIF_ROOMTOL || fabs(q) < 0.5) continue;
			for (k = 0; k < 3; k++) {
				const double u = (q < 0.0) ? -o->e[k] : o->e[k];
				e->p0[k] += 0.5 * e->len * (e->e[k] - u);      /* 中点を動かさない */
				e->e[k] = u;
			}
			break;
		}
		c = dot3(e->nA, e->e);
		for (k = 0; k < 3; k++) e->nA[k] -= c * e->e[k];
		unit3(e->nA);
		cross3(e->nA, e->e, e->tA);
		unit3(e->tA);
	}
	free(r);
	g->nedge_room = g->nedge - first;
	for (i = first; i < g->nedge; i++)
		for (s = 0; s < 2; s++) {
			ga_edge_t *e = &g->edge[i];
			double nf[3], no[3];
			wedge_normal(e, s, nf);
			e->co[s] = nco;
			for (j = first; j < g->nedge; j++) {
				const ga_edge_t *o = &g->edge[j];
				int same = 0;
				if (j == i || !line_on_plane(o, e->p0, nf, GA_DIF_ROOMTOL)) continue;
				for (k = 0; k < 2; k++) {
					wedge_normal(o, k, no);
					if (dot3(no, nf) > 0.9999) same = 1;
				}
				if (!same) continue;
				if (nco >= ccap) {
					int *q;
					ccap = ccap ? 2 * ccap : 64;
					q = (int *)realloc(g->edge_co, (size_t)ccap * sizeof(int));
					if (!q) return 1;
					g->edge_co = q;
				}
				g->edge_co[nco++] = j;
			}
			e->nco[s] = nco - e->co[s];
		}
	return 0;
}

/* ── 稜線の抽出 (setup から 1 回) ── */
int ga_diffr_prepare(ga_t *g)
{
	int n, cap = 0, nbox = 0, npoly = 0, ncurved = 0, nmat = 0, nodd = 0, nbad = 0;
	g->nedge = 0;
	g->nedge_room = 0;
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
						int ne = g->nedge;
						if (add_clipped(g, n, p0, p1, nA, tA, 0.5 * GA_PI, &cap)) goto oom;
						for (; ne < g->nedge; ne++) {
							ga_edge_t *q = &g->edge[ne];
							q->sf[0] = o->surf0 + 2 * u + su;
							q->sf[1] = o->surf0 + 2 * w + sw;
							q->wd[0] = o->hi[w] - o->lo[w];
							q->wd[1] = o->hi[u] - o->lo[u];
						}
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
							int j, ne = g->nedge;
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
							if (add_clipped(g, n, va, vb, o->fn[f], tA, psi, &cap)) goto oom;
							for (; ne < g->nedge; ne++) {
								g->edge[ne].sf[0] = o->surf0 + f;
								g->edge[ne].sf[1] = o->surf0 + h;
								for (j = 0; j < o->fnv[f]; j++) face_width(&g->edge[ne], 0, o->fv[f][j]);
								for (j = 0; j < o->fnv[h]; j++) face_width(&g->edge[ne], 1, o->fv[h][j]);
							}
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
	if (g->diffraction_room && g->mesh && add_room_edges(g, &cap, &nodd, &nbad)) goto oom;
	ga_log(g, "diffraction: first-order edge diffraction (Biot-Tolstoy-Medwin, "
	       "%s wedges) on %d edges (%d box, %d polyhedron obstacles); "
	       "%d edges on or outside the room walls skipped (90-degree fluid "
	       "wedge, no diffraction)", g->diffraction_abs ? "absorbing" : "rigid", g->nedge - g->nedge_room, nbox, npoly, g->nedge_wall);
	if (g->mesh && g->diffraction_room) {
		ga_log(g, "diffraction: also on %d edge(s) of the room mesh where the room turns "
		       "around a corner (more than 180 degrees of air); %s. Reflections on curved "
		       "(smooth) parts are not combined with diffraction", g->nedge_room,
		       g->diffraction_abs ? "with the absorption of the walls there"
		           : "the walls count as rigid there, whatever their absorption");
		if (nodd > 0)
			ga_log(g, "diffraction: %d inner corner(s) of the room mesh whose angle is not "
			       "180 degrees / integer do not diffract here (a weak wave without a "
			       "shadow)", nodd);
		if (nbad > 0)
			ga_log(g, "warning: diffraction: %d edge(s) of the room mesh are skipped "
			       "because more than two triangles meet there or a neighbour has no area",
			       nbad);
	}
	else if (g->mesh)
		ga_log(g, "warning: diffraction: only the edges of obstacles diffract — the edges "
		       "of the room mesh itself do not (set acoustic.ga.diffraction_room_edges = true), "
		       "and reflections on its curved parts are not combined with diffraction");
	if (ncurved > 0)
		ga_log(g, "warning: diffraction: %d curved obstacle(s) have no "
		       "straight edges and do not diffract (their shadow stays "
		       "geometric)", ncurved);
	if (g->diffraction_abs)
		ga_log(g, "diffraction: the absorption of the faces is included (each term of the "
		       "wedge solution weighted with the reflection coefficients; waves along an "
		       "absorbing face lose level by an empirical rule). %s",
		       g->angle_dep ? "The coefficients depend on the angle"
		           : "The coefficients do not depend on the angle; set "
		             "angle_dependent_absorption = true for better accuracy in the shadow");
	else if (nmat > 0)
		ga_log(g, "warning: diffraction: %d obstacle(s) have an absorbing "
		       "material, but edge diffraction is computed for rigid faces "
		       "(set acoustic.ga.diffraction_absorption = true)",
		       nmat);
	ga_log(g, "diffraction: order %d, also via one specular reflection on a room "
	       "wall or a flat face of another obstacle before and/or after the "
	       "edge(s) (image source / image receiver)", g->diffraction_order);
	if (g->diffraction_order >= 2) {
		ga_log(g, "diffraction: second order covers edge pairs joined by a face of "
		       "the same obstacle (over / around a screen or box); %s",
		       (g->diffraction_order >= 4) ? "orders 3 and 4 cover chains of parallel edges "
		           "(fifth or higher order is not included)" :
		       (g->diffraction_order == 3) ? "order 3 covers chains of parallel edges "
		           "(fourth or higher order is not included)" :
		       "third or higher order is not included");
		if (g->diffraction_gap)
			ga_log(g, "diffraction: second order also across free space between "
			       "different obstacles (and edge - reflecting face - edge)");
		else
			ga_log(g, "diffraction: second order between different obstacles is not "
			       "included (set acoustic.ga.diffraction_between_obstacles = true)");
		if (g->diffraction_order >= 3) {        /* 3 次以上の対象にならない組の数 */
			double skew = 0.0;
			int i1, i2;
			for (i1 = 0; i1 < g->nedge; i1++)
				for (i2 = i1 + 1; i2 < g->nedge; i2++)
					if (!edge_parallel(&g->edge[i1], &g->edge[i2])) skew += 1.0;
			ga_log(g, "diffraction: %.0f of %.0f edge pairs are not parallel and "
			       "stay at second order", skew, 0.5 * g->nedge * (g->nedge - 1.0));
		}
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

/* 1 刻みの寄与を作業列 dif へ 3 次ラグランジュで置く。作業列は、面の吸音が同じ
 * バンドの組 ng 個 (剛なら 1 個) を標本ごとに並べたもので、v[] も組ごとの値 */
static void dif_put(const ga_t *g, double *dif, double t, const double *v, int ng,
                    int *nlo, int *nhi)
{
	double x = t * (double)GA_FS, n0d = floor(x), D, h[4];
	int n0, k, q;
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
		for (q = 0; q < ng; q++) dif[(size_t)idx * ng + q] += v[q] * h[k];
		if (idx < *nlo) *nlo = idx;
		if (idx > *nhi) *nhi = idx;
	}
}

/* ── 面の吸音 (acoustic.ga.diffraction_absorption、opt-in) ─────────────
 *
 * beta の 4 つの項は、影の境界 (phi = nu (pi -+ (theta_S - theta_R))) と、面 A・B での
 * 反射の境界 (nu (pi - theta_S - theta_R), nu (pi + theta_S + theta_R)) を 1 つずつ
 * 受け持つ。項ごとに次の重みを掛ける (R_A, R_B = 面の反射係数) :
 *   音源と受音点の間の影の境界の項 1、もう 1 つの影の境界の項 R_A R_B、
 *   面 A の反射の境界の項 R_A、面 B の項 R_B
 * 影の境界で 1、反射の境界で鏡像法の R になるので、直接音・鏡像が途切れる跳びを
 * 打ち消す性質が残る。角度依存吸音の R は、面を見込む側の点の角度で評価する
 * (face_sin)。影の側では、インピーダンス楔の厳密解 (Malyuzhinets) に遠方で近づく
 * (検証 O)。
 *
 * 面に沿う区間 (2 次以上) では、面での反射が波と重なったままなので R ではなく
 * graze_loss = sqrt|F| を掛ける (F = 地表面の伝搬の減衰関数)。
 * 平方根は 2 次元の波動計算に合わせた経験式で、理論から導いたものではない。 */
typedef struct {
	int       ng;                /* 面の吸音が同じバンドの組の数 (剛なら 1) */
	int       rb[GA_NBAND];      /* 組の代表のバンド (-1 = 剛) */
	unsigned  mask[GA_NBAND];    /* 組に入るバンド (ビット) */
} dif_bands_t;

typedef struct {
	int    ng;
	int    on;           /* 0 = 剛 (重みを掛けない) */
	int    adep;         /* 角度依存吸音 */
	double r[GA_NBAND][2], z[GA_NBAND][2];  /* 面 A・B の R と規格化インピーダンス */
	int    rigid[GA_NBAND][2];
	int    hard[2];      /* 1 = R = 1 とみなす (区間が沿う面) */
	double sg;           /* 経路と稜線のなす角の sin (最短経路で評価) */
	double kw[GA_NBAND]; /* 波数 (組の代表のバンドの中心) */
	double lS[2], lR[2]; /* 音源側・受音側の区間が面 A・B の上を進む長さ (幅まで) */
	double cS[2], cR[2]; /* その長さが区間に占める割合 */
} wmat_t;

static int face_rigid(const ga_t *g, const ga_edge_t *e, int side, int band)
{
	return !(g->surf[e->sf[side]].alpha[band] > 0.0);
}

static double path_sin(double r1, double d1, double r2, double d2);

/* 経路の、稜線の前後の区間 (稜線からの距離 r と稜線方向のずれ d) を材質に入れる */
static void mat_path(const ga_edge_t *e, double r1, double d1, double r2, double d2, wmat_t *m)
{
	const double l1 = sqrt(r1 * r1 + d1 * d1), l2 = sqrt(r2 * r2 + d2 * d2);
	int s;
	m->sg = fmin(path_sin(r1, d1, r2, d2), 1.0);
	for (s = 0; s < 2; s++) {
		m->lS[s] = fmin(l1, e->wd[s]);
		m->lR[s] = fmin(l2, e->wd[s]);
		m->cS[s] = (l1 > 0.0) ? m->lS[s] / l1 : 1.0;
		m->cR[s] = (l2 > 0.0) ? m->lR[s] / l2 : 1.0;
	}
}

/* 稜線 e の面の材質 (バンドの組ごと) */
static void wedge_mat(const ga_t *g, const ga_edge_t *e, const dif_bands_t *bd, wmat_t *m)
{
	int s, q;
	m->ng = bd->ng;
	m->on = 0;
	m->adep = g->angle_dep;
	m->sg = 1.0;
	for (s = 0; s < 2; s++) {        /* mat_path で決めるまでの仮の値 */
		m->lS[s] = m->lR[s] = e->wd[s];
		m->cS[s] = m->cR[s] = 1.0;
	}
	m->hard[0] = m->hard[1] = 0;
	for (q = 0; q < bd->ng; q++)
		for (s = 0; s < 2; s++) {
			const ga_surf_t *f = &g->surf[e->sf[s]];
			const int b = bd->rb[q];
			m->rigid[q][s] = (b < 0) || face_rigid(g, e, s, b);
			if (m->rigid[q][s]) continue;
			m->r[q][s] = f->refl[b];
			/* 角度依存でなければ、R = (z - 1) / (z + 1) (垂直入射) となる z */
			m->z[q][s] = g->angle_dep ? f->zeta[b] : (1.0 + f->refl[b]) / (1.0 - f->refl[b]);
			m->kw[q] = 2.0 * GA_PI * GA_BAND_F0 * (double)(1 << b) / GA_C0;
			m->on = 1;
		}
}

/* 面から測った角 a, b の 2 点に対する、入射角の cos の代表値 (稜線に直交する断面で)。
 * 片方だけが面を見込むならその点の値、両方なら重み付き平均 : 反射の境界 (a + b = pi)
 * では 2 つの値が一致し、点が面の延長を横切る所で値が跳ばず、a と b について対称 */
static double face_sin(double a, double b)
{
	const double p = (a < GA_PI) ? GA_PI - a : 0.0, q = (b < GA_PI) ? GA_PI - b : 0.0;
	double s;
	if (p + q <= 0.0) return 0.0;
	s = (p * p * sin(a) + q * q * sin(b)) / (p * p + q * q);
	return (s > 0.0) ? s : 0.0;
}

/* |F| : インピーダンス面に沿って進む球面波の減衰関数 F = 1 - sqrt(pi) z exp(z^2) erfc(z)、
 * z = exp(-i pi/4) x。Humlicek (1982) の有理近似 (誤差 1e-4 程度) */
static double ground_loss(double x)
{
	const double c = sqrt(0.5) * x, u = x * x;      /* z = c (1 - i)、z^2 = -i u */
	static const double P[5] = { 16.4955, 20.20933, 11.96482, 3.778987, 0.5642236 };
	static const double Q[6] = { 16.4955, 38.82363, 39.27121, 21.69274, 6.699398, 1.0 };
	double pr = P[4], pi = 0.0, qr = Q[5], qi = 0.0, d, wr, wi, fr, fi;
	int i;
	if (2.0 * c >= 5.5)       /* 1 - sqrt(pi) z w を約分した形 (桁落ちしない) */
		return sqrt((0.5625 + 0.25 * u * u) / ((0.75 - u * u) * (0.75 - u * u) + 9.0 * u * u));
	for (i = 3; i >= 0; i--) {
		const double t = c * (pr + pi) + P[i];
		pi = c * (pi - pr); pr = t;
	}
	for (i = 4; i >= 0; i--) {
		const double t = c * (qr + qi) + Q[i];
		qi = c * (qi - qr); qr = t;
	}
	d = qr * qr + qi * qi;
	wr = (pr * qr + pi * qi) / d; wi = (pi * qr - pr * qi) / d;
	d = sqrt(GA_PI) * c;
	fr = 1.0 - d * (wr + wi);
	fi = -d * (wi - wr);
	return sqrt(fr * fr + fi * fi);
}

/* 面 side の反射係数。平面波の R に、面すれすれに進む球面波の補正を足す :
 * 平面波のままだと、角度依存吸音ではかすめる入射で R = -1 になって回折が消えるが、
 * 実際の音は面に沿う減衰までしか下がらない (球面波の反射係数 Q = R + (1 - R) F)。
 * すれすれで Q = 2 H - 1 とし、面から離れると F とともに消す。H は、面が音源 (受音点)
 * まで続くとき F、面が短いとき graze_loss と同じ sqrt F (面に沿う 2 次回折とつながる)。
 * 間の指数は経験式で、1 つの角・衝立の 2 次元の波動計算と比べて決めた。鏡像が届く側と反射の境界では、鏡像法と同じ R のまま (そこで途切れる像と
 * 打ち消し合うため) */
static double mat_refl(const wmat_t *m, int q, int side, double a, double b)
{
	const double p = (a < GA_PI) ? GA_PI - a : 0.0, t = (b < GA_PI) ? GA_PI - b : 0.0;
	double s, R, l, c, x, F0, H, w;
	if (m->hard[side] || m->rigid[q][side]) return 1.0;
	s = m->sg * face_sin(a, b);
	R = m->adep ? (m->z[q][side] * s - 1.0) / (m->z[q][side] * s + 1.0) : m->r[q][side];
	if (p + t <= 0.0 || p + t >= GA_PI) return R;
	w = 1.0;
	if (p > 0.0 && t > 0.0) {       /* 両方が面を見込む : 反射の境界で 0、面の延長で 1 */
		w = fmin(1.0, (a + b - GA_PI) / fmin(a, b));
		w = w * w * (3.0 - 2.0 * w);
	}
	l = (p * p * m->lS[side] + t * t * m->lR[side]) / (p * p + t * t);
	c = (p * p * m->cS[side] + t * t * m->cR[side]) / (p * p + t * t);
	x = sqrt(0.5 * m->kw[q] * l);
	F0 = ground_loss(x / m->z[q][side]);
	H = pow(F0, 0.5 + 0.5 * c * c * c * c);
	w *= ground_loss(x * (1.0 / m->z[q][side] + s)) / F0;
	return R + w * (m->adep ? (1.0 - R) * H : 2.0 * H - 1.0 - R);
}

/* 組 q での beta の 4 項の重み (並びは wedge_set と同じ) */
static void wedge_weight(const wmat_t *m, int q, double thw, double thS, double thR, double wt[4])
{
	const double ra = mat_refl(m, q, 0, thS, thR), rb = mat_refl(m, q, 1, thw - thS, thw - thR);
	wt[0] = ra;
	wt[1] = (thR >= thS) ? ra * rb : 1.0;
	wt[2] = (thR >= thS) ? 1.0 : ra * rb;
	wt[3] = rb;
}

/* 稜線 e の面 side に沿って距離 l 進むことによる振幅の低下 (剛な面との比) */
static double graze_loss(const ga_t *g, const ga_edge_t *e, int side, int band, double l)
{
	const ga_surf_t *s = &g->surf[e->sf[side]];
	double z;
	if (band < 0 || face_rigid(g, e, side, band)) return 1.0;
	/* 角度依存でなければ、R = (z - 1) / (z + 1) (垂直入射) となる z */
	z = g->angle_dep ? s->zeta[band] : (1.0 + s->refl[band]) / (1.0 - s->refl[band]);
	return sqrt(ground_loss(sqrt(GA_PI * GA_BAND_F0 * (double)(1 << band) * l / GA_C0) / z));
}

/* 楔 1 つの角度だけで決まる定数 (稜線に沿った積分の外で 1 回計算する) */
typedef struct {
	double nu;
	int    ng;        /* 面の吸音が同じバンドの組の数 */
	int    on;        /* 1 = 組ごとの重み wt を掛ける */
	double wt[GA_NBAND][4];
	double sn[4];     /* sin(phi) */
	double ds[4];     /* 2 sin^2(phi/2) = 1 - cos(phi) */
	double eps;       /* 山の幅 (eta の単位) = min 2|sin(phi/2)| / nu */
} wedge_t;

static void wedge_set(wedge_t *w, double nu, double thS, double thR, const wmat_t *m)
{
	int s1, s2, k = 0;
	w->nu = nu;
	w->ng = m->ng;
	w->on = m->on;
	if (m->on)
		for (k = 0; k < m->ng; k++) wedge_weight(m, k, GA_PI / nu, thS, thR, w->wt[k]);
	k = 0;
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

/* 稜線上の点 z での beta[組]。両端までの距離 m, l も返す。 */
static void wedge_beta(const wedge_t *w, double z, double zS, double rS,
                       double zR, double rR, double *m, double *l, double *beta)
{
	double A = z - zS, B = z - zR, ml, P, num, x, eta, sh;
	int k, q;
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
	for (q = 0; q < w->ng; q++) beta[q] = 0.0;
	for (k = 0; k < 4; k++) {
		double den = 2.0 * sh * sh + w->ds[k];
		if (!(den > 0.0)) continue;
		if (!w->on) for (q = 0; q < w->ng; q++) beta[q] += w->sn[k] / den;
		else for (q = 0; q < w->ng; q++) beta[q] += w->wt[q][k] * (w->sn[k] / den);
	}
}

/* 稜線上の点 z を通る 1 次の経路の被積分関数 -nu/(16 pi^2) beta/(m l) x 刻み h。
 * m + l を返す。 */
static double btm_kernel(const wedge_t *w, double z, double zS, double rS,
                         double zR, double rR, double h, double *v)
{
	double m, l;
	int q;
	wedge_beta(w, z, zS, rS, zR, rR, &m, &l, v);
	for (q = 0; q < w->ng; q++) v[q] = -w->nu / (16.0 * GA_PI * GA_PI) * v[q] / (m * l) * h;
	return m + l;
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
	/* メッシュの室の面は凹んだり穴があったりするので、点ごとに調べる */
	if (g->surf[v->ref].mesh && !ga_surf_contains(&g->surf[v->ref], X)) return 0;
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

/* 像 p を頂点、多角形 V[0..n-1] を底とする錐の側面 (辺ごとの平面) で、稜線 e の区間
 * [lo, hi] を切る。q = 稜線の両端 (p から見た位置)、c = 多角形の中の点 (同) */
static void cone_clip(const ga_edge_t *e, const double p[3], double V[][3], int n,
                      double q[2][3], const double c[3], double *lo, double *hi)
{
	int i, k;
	for (i = 0; i < n && *lo < *hi; i++) {
		double a[3], b[3], m[3], sg;
		for (k = 0; k < 3; k++) {
			a[k] = V[i][k] - p[k];
			b[k] = V[(i + 1) % n][k] - p[k];
		}
		cross3(a, b, m);
		sg = (dot3(m, c) < 0.0) ? -1.0 : 1.0;
		range_clip(sg * dot3(m, q[0]), sg * dot3(m, q[1]), e->len, lo, hi);
	}
}

/* 室の稜線 e が面 s の平面に載っているか */
static int edge_on_surf(const ga_surf_t *s, const ga_edge_t *e)
{
	double Q[3];
	int k;
	for (k = 0; k < 3; k++) Q[k] = e->p0[k] + e->len * e->e[k];
	return fabs(ga_surf_front(s, e->p0)) <= e->tol && fabs(ga_surf_front(s, Q)) <= e->tol;
}

/* 端 v が稜線 e を照らしうるか。障害物の面での反射なら、反射点が面の中に
 * 落ちる稜線の区間 [zlo, zhi] を求める : 像 p を頂点、面の多角形を底とする錐の
 * 側面 (辺ごとの平面) と、面の表側の半空間で稜線を切る。空なら 0。
 * メッシュの室の面は三角形の集まりなので、三角形ごとの区間を合わせた範囲にする
 * (間に穴があれば end_visible が点ごとに除く)。 */
static int end_range(const ga_t *g, const ga_edge_t *e, dif_end_t *v)
{
	const ga_surf_t *s;
	double V[4][3], c[3] = { 0, 0, 0 }, q[2][3];
	int i, k, n;
	v->zlo = -1.0;
	v->zhi = e->len + 1.0;
	if (v->ref < GA_NWALL) return 1;
	s = &g->surf[v->ref];
	if (e->geom >= 0) { if (s->geom == e->geom) return 0; }  /* 凸形状の自分の面からは届かない */
	else if (edge_on_surf(s, e)) return 0;  /* 稜線を含む面での反射は楔の解が含む */
	n = s->mesh ? 0 : surf_verts(s, V);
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
	if (s->mesh) {
		const ga_mesh_t *m = s->mesh;
		double lo = e->len, hi = 0.0;
		for (i = m->gstart[s->grp]; i < m->gstart[s->grp + 1]; i++) {
			const int *t = m->t + 3 * (size_t)m->gtri[i];
			double a = v->zlo, b = v->zhi;
			for (k = 0; k < 3; k++) memcpy(V[k], m->v + 3 * (size_t)t[k], sizeof(V[k]));
			for (k = 0; k < 3; k++) c[k] = (V[0][k] + V[1][k] + V[2][k]) / 3.0 - v->p[k];
			cone_clip(e, v->p, V, 3, q, c, &a, &b);
			if (a < b) { lo = fmin(lo, a); hi = fmax(hi, b); }
		}
		v->zlo = lo;
		v->zhi = hi;
	}
	else cone_clip(e, v->p, V, n, q, c, &v->zlo, &v->zhi);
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
		if (!s->img || (w >= GA_NWALL && ga_surf_front(s, P) <= 1e-9)) continue;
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

/* 稜線からの距離 r1, r2・稜線方向のずれ d1, d2 の 2 区間が稜線となす角の sin */
static double path_sin(double r1, double d1, double r2, double d2)
{
	return (r1 + r2) / (sqrt(r1 * r1 + d1 * d1) + sqrt(r2 * r2 + d2 * d2));
}

/* 稜線 e の 1 本の経路族 (端の変種 Sv -> 稜線 -> Rv) を作業列に積分する。
 * 面の吸音はバンドの組 bd ごと。
 * 何か置いたら 1。見かけの頂点の位置を *zc に返す。 */
static int dif_integrate(const ga_t *g, double *dif, const ga_edge_t *e, const dif_bands_t *bd,
                         const dif_end_t *Sv, const dif_end_t *Rv, double sdelay, int *nlo, int *nhi,
                         double *zc)
{
	const double du = GA_C0 / (8.0 * GA_FS);        /* 2 du = c dt / 4 (1 刻みの経路長の変化の上限) */
	double zS, rS, thS, zR, rR, thR, z0;
	wedge_t wg;
	wmat_t ma;
	int side, any = 0;

	edge_local(e, Sv->p, &zS, &rS, &thS);
	edge_local(e, Rv->p, &zR, &rR, &thR);
	if (rS < 1e-9 || rR < 1e-9) return 0;
	/* 楔の流体側 [0, theta_w] にいない (形状の裏側) — 稜線が見えない */
	if (thS > e->thw + 1e-12 || thR > e->thw + 1e-12) return 0;
	if (thS > e->thw) thS = e->thw;
	if (thR > e->thw) thR = e->thw;
	z0 = (zS * rR + zR * rS) / (rS + rR);           /* m + l が最小の点 */
	*zc = (z0 < 0.0) ? 0.0 : (z0 > e->len) ? e->len : z0;
	wedge_mat(g, e, bd, &ma);
	mat_path(e, rS, *zc - zS, rR, *zc - zR, &ma);
	wedge_set(&wg, e->nu, thS, thR, &ma);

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
			double umin = GA_DIF_UMIN * e->len, um, z, path, v[GA_NBAND];
			if (umin > ub) umin = ub;
			um = 0.5 * umin; z = z0 + side * um;
			path = btm_kernel(&wg, z, zS, rS, zR, rR, umin, v);
			if (edge_point_visible(g, e, z, Sv, Rv)) {
				dif_put(g, dif, sdelay + path / GA_C0, v, bd->ng, nlo, nhi);
				any = 1;
			}
			u = umin;
		}
		while (u < ub) {
			double z = z0 + side * u, A = z - zS, B = z - zR, dp, h, un, um, path, v[GA_NBAND];
			/* |d(m+l)/dz| = |A/m + B/l| (経路時間の変化率 x c) */
			dp = fabs(A / sqrt(rS * rS + A * A) + B / sqrt(rR * rR + B * B));
			h = GA_DIF_GROW * u;
			if (dp * h > 2.0 * du) h = 2.0 * du / dp;   /* 2 du = c dt / 4 */
			un = (u + h < ub) ? u + h : ub;
			um = 0.5 * (u + un);
			z = z0 + side * um;
			path = btm_kernel(&wg, z, zS, rS, zR, rR, un - u, v);
			if (sdelay + path / GA_C0 < g->duration &&
			    edge_point_visible(g, e, z, Sv, Rv)) {
				dif_put(g, dif, sdelay + path / GA_C0, v, bd->ng, nlo, nhi);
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
	const double dt = fmax(e->tol, o->tol);
	int k, seen = 0;
	*th = -1.0;
	for (k = 0; k < 2; k++) {
		double f, tol = 1e-7;
		edge_point(o, k ? o->len : 0.0, P);
		edge_local(e, P, &z[k], &r[k], &t);
		if (r[k] < 1e-9 || r[k] < dt) { r[k] = 0.0; continue; }     /* 共有する頂点 */
		if (dt > 0.0) tol = fmax(tol, dt / r[k]);      /* 室のメッシュは座標が丸めてある */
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
static void dif_spread(const ga_t *g, double *dif, double t, double a, double b,
                       const double *v, int ng, int *nlo, int *nhi)
{
	double hi = (a > b) ? a : b, lo = (a > b) ? b : a;
	double half = hi + 0.5 * lo, wid = 2.0 * half * GA_FS, sum = 0.0;
	int n, k, pass, j;
	if (wid < 0.7) { dif_put(g, dif, t, v, ng, nlo, nhi); return; }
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
			double *q = dif + (size_t)i0[k] * ng;
			for (j = 0; j < ng; j++) {
				double u = v[j] * w[k] / sum;
				q[j] += u * h0[k]; q[ng + j] += u * h1[k];
				q[2 * ng + j] += u * h2[k]; q[3 * ng + j] += u * h3[k];
			}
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
			else {
				double u[GA_NBAND];
				for (j = 0; j < ng; j++) u[j] = v[j] * w / sum;
				dif_put(g, dif, t + d, u, ng, nlo, nhi);
			}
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

/* 室の稜線 e の面 (法線 nf) に沿う区間 P -> Q が、面の切れ目 (同じ平面に載る別の稜線) を
 * 渡るか。渡る区間は面に沿わず、自由空間を渡る 2 次回折の担当 (gap_live) */
static int face_broken(const ga_t *g, const ga_edge_t *e, const double nf[3],
                       const double P[3], const double Q[3])
{
	const int side = (dot3(nf, e->nA) > 0.9999) ? 0 : 1;
	int i, k;
	for (i = 0; i < e->nco[side]; i++) {
		const ga_edge_t *o = &g->edge[g->edge_co[e->co[side] + i]];
		double w[3], a[3], b[3], ha, hb, z;
		cross3(nf, o->e, w);
		for (k = 0; k < 3; k++) { a[k] = P[k] - o->p0[k]; b[k] = Q[k] - o->p0[k]; }
		ha = dot3(a, w);
		hb = dot3(b, w);
		if (fabs(ha) <= GA_DIF_ROOMTOL || fabs(hb) <= GA_DIF_ROOMTOL || (ha > 0.0) == (hb > 0.0))
			continue;
		z = (dot3(a, o->e) * hb - dot3(b, o->e) * ha) / (hb - ha);
		if (z >= 0.0 && z <= o->len) return 1;
	}
	return 0;
}

/* 室の稜線 e1 -> (面 mid で反射 ->) e2 が、室の 1 つの平らな面に沿ってつながるか。区間が
 * 面の切れ目を渡るかは点ごとに face_broken で見る。*any に、切れ目になりうる稜線が
 * あるかを返す */
static int room_joined(const ga_t *g, const ga_edge_t *e1, const ga_edge_t *e2, int mid, int *any)
{
	ga_edge_t em = *e2;
	dif_line_t ln;
	double t1, t2, n1[3], n2[3];
	int s1;
	*any = 0;
	if (e1->geom >= 0 || e2->geom >= 0) return 0;
	if (mid < 0) { if (e1 == e2) return 0; }
	else {
		const ga_surf_t *s = &g->surf[mid];
		if (!s->img || !surf_live(g, mid) || edge_on_surf(s, e1) || edge_on_surf(s, e2)) return 0;
		edge_mirror(g, e2, mid, &em);
	}
	if (!edge_on_face(e1, &em, &ln, &t1) || !edge_on_face(&em, e1, &ln, &t2)) return 0;
	s1 = (t1 != 0.0);
	wedge_normal(e1, s1, n1);
	wedge_normal(&em, t2 != 0.0, n2);
	if (dot3(n1, n2) < 0.5) return 0;          /* 同じ平面の表と裏 */
	*any = e1->nco[s1] > 0;
	return 1;
}

/* 2 本の稜線の間の区間 Z1 -> Z2 が通るか。mid >= 0 なら面 surf[mid] (障害物が接している壁か、別の障害物の面) で 1 回反射する :
 * 面に沿った波なので、反射点 X もその障害物の面の上 (壁に接した縁) に
 * なければならない。面の上に載った別の障害物は区間と底面を共有するだけなので、
 * 区間を面から法線 nf の向きに僅かに浮かせて調べる (浮かせないと素通りする)。 */
static int mid_visible(const ga_t *g, const ga_edge_t *e, int mid, const double nf[3],
                       const double Y1[3], const double Y2[3])
{
	const double lift = (e->geom < 0) ? GA_DIF_ROOMLIFT : GA_DIF_LIFT;
	double Z1[3], Z2[3];
	const ga_geom_t *o;
	const ga_surf_t *s;
	double X[3], q[3], d1, d2, t;
	int k;
	for (k = 0; k < 3; k++) {
		Z1[k] = Y1[k] + lift * nf[k];
		Z2[k] = Y2[k] + lift * nf[k];
	}
	if (mid < 0) return !(e->geom < 0 && face_broken(g, e, nf, Y1, Y2)) &&
	                    !ga_seg_blocked(g, Z1, Z2, e->geom);
	s = &g->surf[mid];
	d1 = ga_surf_front(s, Z1); d2 = ga_surf_front(s, Z2);
	if (d1 < 0.0 || d2 < 0.0) return 0;
	if (d1 + d2 < 1e-12) return 0;
	t = d1 / (d1 + d2);
	for (k = 0; k < 3; k++) X[k] = Z1[k] + t * (Z2[k] - Z1[k]);
	if (s->axis >= 0) X[s->axis] = s->coord;      /* 平面の上へ (鏡映しない 2 点の内分なので浮いている) */
	else {
		t = ga_surf_front(s, X);
		for (k = 0; k < 3; k++) X[k] -= t * s->n[k];
	}
	if (mid >= GA_NWALL && !ga_surf_contains(s, X)) return 0;
	if (e->geom < 0)               /* 室の稜線 : 面が反射面まで途切れずに続くか */
		return !face_broken(g, e, nf, Y1, X) && !face_broken(g, e, nf, X, Y2) &&
		       !ga_seg_blocked(g, Z1, X, -1) && !ga_seg_blocked(g, X, Z2, -1);
	o = &g->geom[e->geom];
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
static int dif_integrate2(const ga_t *g, double *dif, const ga_edge_t *e1, const ga_edge_t *e2, int mid, const dif_bands_t *bd,
                          const dif_end_t *Sv, const dif_end_t *Rv, double sdelay,
                          int *nlo, int *nhi, double *z1c, double *z2c)
{
	const double coef = 0.5 * e1->nu * e2->nu / (64.0 * GA_PI * GA_PI * GA_PI);
	double loss[GA_NBAND];   /* 面に沿う区間の低下 (組ごと) */
	ga_edge_t em;            /* 展開した e2 */
	dif_line_t o2, o1;       /* o2 : e2 の点を e1 の座標で、o1 : e1 の点を e2 の座標で */
	double zS, rS, thS, zR, rR, thR, th12, th21, a1, a2, x, nf[3];
	wedge_t wa, wb;
	wmat_t ma, mb;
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
	wedge_mat(g, e1, bd, &ma);          /* 山の幅は吸音に依らない (重みは下で決める) */
	wedge_mat(g, e2, bd, &mb);
	ma.hard[th12 != 0.0] = 1;                /* 2 本が載る面では R ではなく面に沿う減衰 */
	mb.hard[th21 != 0.0] = 1;
	wedge_set(&wa, e1->nu, thS, th12, &ma);
	wedge_set(&wb, e2->nu, th21, thR, &mb);
	/* 影の境界に近い (山が鋭い) 方の端を内側の積分に置く : 内側の山の上では
	 * 経路長が z2 について極小で、z1 方向の変化量がそのまま時間幅になる。
	 * 応答は端の入れ替えについて対称 (相反性) なので、入れ替えて計算する */
	if (wa.eps < wb.eps)
		return dif_integrate2(g, dif, e2, e1, mid, bd, Rv, Sv, sdelay, nlo, nhi, z2c, z1c);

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
	{
		const double zE = o2.z0 + o2.dz * a2, rE = o2.r0 + o2.dr * a2, l = sqrt(rE * rE + (a1 - zE) * (a1 - zE));
		const double zF = o1.z0 + o1.dz * a1, rF = o1.r0 + o1.dr * a1;
		mat_path(e1, rS, a1 - zS, rE, a1 - zE, &ma);
		mat_path(e2, rF, a2 - zF, rR, a2 - zR, &mb);
		wedge_set(&wa, e1->nu, thS, th12, &ma);
		wedge_set(&wb, e2->nu, th21, thR, &mb);
		for (k = 0; k < bd->ng; k++)
			loss[k] = sqrt(graze_loss(g, e1, th12 != 0.0, bd->rb[k], l) *
			               graze_loss(g, e2, th21 != 0.0, bd->rb[k], l));
	}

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
			double m1, m2, m2b, m3, b1[GA_NBAND], b2[GA_NBAND], v[GA_NBAND], t, d1, d2;
			if (y + h2 > e2->len) h2 = e2->len - y;
			z2 = y + 0.5 * h2;
			y += h2;
			zE = o2.z0 + o2.dz * z2; rE = o2.r0 + o2.dr * z2;
			if (rE < 1e-12 || z2 < Rv->zlo || z2 > Rv->zhi) continue;
			edge_point(e2, z2, Z2);
			if (!edge_open(g, e2, Z2) || !end_visible(g, e2, Z2, Rv) ||
			    !mid_visible(g, e1, mid, nf, Z1, Z2))
				continue;
			wedge_beta(&wa, z1, zS, rS, zE, rE, &m1, &m2, b1);
			wedge_beta(&wb, z2, zF, rF, zR, rR, &m2b, &m3, b2);
			t = sdelay + (m1 + m2 + m3) / GA_C0;
			if (t >= g->duration) continue;
			/* 経路時間の z1, z2 方向の変化量 (マスの幅ぶん) */
			d1 = m1p + (z1 - zE) / m2;
			d2 = (z2 - zF) / m2 + (z2 - zR) / m3;
			for (k = 0; k < bd->ng; k++)
				v[k] = coef * b1[k] * b2[k] / (m1 * m2 * m3) * h1 * h2 * loss[k];
			dif_spread(g, dif, t,
			           fabs(d1 + ridge_shift(h1, m2) * o1.dz * d2) * h1 / GA_C0,
			           fabs(d2) * h2 / GA_C0,
			           v, bd->ng, nlo, nhi);
			any = 1;
		}
	}
	return any;
}

/* ── 自由空間を渡る 2 次回折 (別々の障害物の稜線の間) ────────────────── */

/* 稜線 o の点 s を稜線 e のローカル直交座標 (tA, nA, e) で表した 1 次式 */
typedef struct { double x0, dx, y0, dy, z0, dz, tol; } dif_skew_t;

static void skew_set(const ga_edge_t *e, const ga_edge_t *o, dif_skew_t *q)
{
	double d[3];
	int k;
	q->tol = fmax(e->tol, o->tol);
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
	double tol = 1e-9;
	double x = q->x0 + s * q->dx, y = q->y0 + s * q->dy, a;
	*r = sqrt(x * x + y * y);
	*z = q->z0 + s * q->dz;
	if (*r < 1e-9 || *r < q->tol) return 0;
	if (q->tol > 0.0) tol = fmax(tol, q->tol / *r);    /* 室のメッシュは座標が丸めてある */
	a = atan2(y, x);
	if (a < -tol) a += 2.0 * GA_PI;
	if (a > thw + tol) return 0;
	*graze = (a < tol || a > thw - tol);
	if (a < 0.0) a = 0.0;
	if (a > thw) a = thw;
	if (*graze && q->tol > 0.0) a = (a < 0.5 * thw) ? 0.0 : thw;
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
	if (g->mesh && ga_mesh_blocks(g->mesh, P, Q)) return 1;
	for (k = 0; k < g->ngeom; k++)
		if (k != a && k != b && ga_seg_hits(g, k, P, Q)) return 1;
	return 0;
}

/* e1 の点 Z1 -> (面 mid で反射 ->) e2 の点 Z2 が通るか。Z2m は展開した (鏡映した)
 * Z2。楔の剛体側でないことは呼び出し側で確かめてあるので、区間の端が載る
 * 障害物はその区間を遮らない (凸形状) */
static int gap_visible(const ga_t *g, const ga_edge_t *e1, const ga_edge_t *e2, int mid,
                       const double Z1[3], const double Z2[3], const double Z2m[3],
                       const double l1[3], const double l2[3])
{
	const ga_surf_t *s;
	double X[3], P[3], Q[3], l[3], h;
	int k;
	for (k = 0; k < 3; k++) { l[k] = l1[k] + l2[k]; P[k] = Z1[k] + l1[k]; Q[k] = Z2[k] + l2[k]; }
	if (mid < 0) return !gap_blocked(g, P, Q, e1->geom, e2->geom);
	s = &g->surf[mid];
	if (!plane_cross(s, Z1, Z2m, X)) return 0;
	/* 反射点も反射面の中でずらす (面の根元の線は、床などの面の縁でもある) */
	if (s->axis >= 0) l[s->axis] = 0.0;
	else for (h = dot3(l, s->n), k = 0; k < 3; k++) l[k] -= h * s->n[k];
	for (k = 0; k < 3; k++) X[k] += l[k];
	if (mid >= GA_NWALL && !ga_surf_contains(s, X)) return 0;
	return !gap_blocked(g, P, X, e1->geom, e1->geom) &&
	       !gap_blocked(g, X, Q, e2->geom, e2->geom);
}

/* 室の稜線の面をかすめる (graze) 区間の遮蔽を調べるときの、端の浮かし量。面の上に
 * 出張った物は底の辺を区間と共有するだけなので、浮かせないと素通りする */
static void graze_lift(const ga_edge_t *e, double th, int graze, double l[3])
{
	int k;
	l[0] = l[1] = l[2] = 0.0;
	if (e->geom >= 0 || !graze) return;
	wedge_normal(e, th > 0.5 * e->thw, l);
	for (k = 0; k < 3; k++) l[k] *= GA_DIF_ROOMLIFT;
}

/* 面に沿ってつながる 2 本の室の稜線 (room_joined) のうち、区間が面の切れ目を渡る点か
 * (面に沿う点は dif_integrate2 が数える)。lf = 面の側へ浮かす向き */
static int gap_broken(const ga_t *g, const ga_edge_t *e1, int mid, const double lf[3],
                      const double Z1[3], const double Z2[3], const double Z2m[3])
{
	double nf[3], X[3];
	int k;
	for (k = 0; k < 3; k++) nf[k] = lf[k] / GA_DIF_ROOMLIFT;
	if (mid < 0) return face_broken(g, e1, nf, Z1, Z2);
	return plane_cross(&g->surf[mid], Z1, Z2m, X) &&
	       (face_broken(g, e1, nf, Z1, X) || face_broken(g, e1, nf, X, Z2));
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
                             const ga_edge_t *e2, int mid, const dif_bands_t *bd, const dif_end_t *Sv,
                             const dif_end_t *Rv, double sdelay, int *nlo, int *nhi,
                             double *z1c, double *z2c, int swapped)
{
	const double coef = e1->nu * e2->nu / (64.0 * GA_PI * GA_PI * GA_PI);
	ga_edge_t em;
	dif_skew_t o2, o1;        /* o2 : e2 の点を e1 の座標で、o1 : e1 の点を e2 の座標で */
	double zS, rS, thS, zR, rR, thR, a1, a2, x, sb[4];
	double r, z, th;
	int k, n, gz, any = 0, par, brk;
	dif_grid_t out;
	wedge_t wa, wb;
	wmat_t ma[3], mb[3];      /* [0] かすめない、[1 + side] 面 side の延長をかすめる */
	double la[2][GA_NBAND], lb[2][GA_NBAND];   /* その面に沿う低下 (組ごと) */
	const int joined = room_joined(g, e1, e2, mid, &brk);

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
	{       /* 面の吸音。面の延長をかすめる区間では、その面に沿う減衰にする */
		const double z2 = o2.z0 + a2 * o2.dz, z1 = o1.z0 + a1 * o1.dz;
		double X = o2.x0 + a2 * o2.dx, Y = o2.y0 + a2 * o2.dy, rE = sqrt(X * X + Y * Y), rF, l;
		X = o1.x0 + a1 * o1.dx; Y = o1.y0 + a1 * o1.dy; rF = sqrt(X * X + Y * Y);
		l = sqrt(rE * rE + (a1 - z2) * (a1 - z2));
		wedge_mat(g, e1, bd, &ma[0]);
		mat_path(e1, rS, a1 - zS, rE, a1 - z2, &ma[0]);
		wedge_mat(g, e2, bd, &mb[0]);
		mat_path(e2, rF, a2 - z1, rR, a2 - zR, &mb[0]);
		for (k = 0; k < 2; k++) {
			ma[1 + k] = ma[0]; mb[1 + k] = mb[0];
			ma[1 + k].hard[k] = 1; mb[1 + k].hard[k] = 1;
			for (n = 0; n < bd->ng; n++) {
				la[k][n] = graze_loss(g, e1, k, bd->rb[n], fmin(l, e1->wd[k]));
				lb[k][n] = graze_loss(g, e2, k, bd->rb[n], fmin(l, e2->wd[k]));
			}
		}
	}
	wa.eps = wb.eps = 1e30;
	if (skew_at(&o2, e1->thw, a2, &r, &z, &th, &gz)) {
		wedge_set(&wa, e1->nu, thS, th, &ma[0]);
		wa.eps *= rS * r / (rS + r);
	}
	if (skew_at(&o1, e2->thw, a1, &r, &z, &th, &gz)) {
		wedge_set(&wb, e2->nu, th, thR, &mb[0]);
		wb.eps *= rR * r / (rR + r);
	}
	/* 山の鋭い方を内側に (dif_integrate2 と同じ)。決まらないとき (最短経路の点が
	 * 楔の剛体側) は稜線の番号順にして、音源・受音点の入れ替えで計算が変わらない
	 * ようにする。鏡映は対合なので mid は同じ */
	if (!swapped && (wa.eps < wb.eps || (wa.eps == wb.eps && e1 > e2)))
		return dif_integrate_gap(g, dif, e2, e1, mid, bd, Rv, Sv, sdelay, nlo, nhi,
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
		n = skew_bounds(&o2, e1->thw, e2->len, thS, sb);
		for (k = 0; k < n; k++) {
			X = o2.x0 + sb[k] * o2.dx; Y = o2.y0 + sb[k] * o2.dy; r = sqrt(X * X + Y * Y);
			z = (zS * r + (o2.z0 + sb[k] * o2.dz) * rS) / (rS + r);
			if (z >= 0.0 && z <= e1->len) grid_add(&out, z, GA_DIF2_WMIN, GA_DIF2_WMIN);
		}
		n = skew_bounds(&o1, e2->thw, e1->len, thR, sb);
		for (k = 0; k < n; k++) grid_add(&out, sb[k], GA_DIF2_WMIN, GA_DIF2_WMIN);
	}

	for (x = 0.0; e1->len - x > 1e-12; ) {
		double h1 = grid_step(&out, x), z1, zF, rF, thF, Z1[3], y, m1p, kz, l1[3], l2[3];
		int g1;
		dif_grid_t in;
		if (x + h1 > e1->len) h1 = e1->len - x;
		z1 = x + 0.5 * h1;
		x += h1;
		if (z1 < Sv->zlo || z1 > Sv->zhi) continue;
		if (!skew_at(&o1, e2->thw, z1, &rF, &zF, &thF, &g1)) continue;
		edge_point(e1, z1, Z1);
		if (!edge_open(g, e1, Z1) || !end_visible(g, e1, Z1, Sv)) continue;
		wedge_set(&wb, e2->nu, thF, thR, &mb[g1 ? 1 + (thF != 0.0) : 0]);
		graze_lift(e2, thF, g1, l2);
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
				wedge_set(&wa, e1->nu, thS, th, &ma[0]);
				grid_add(&in, root[k], wa.eps / den, GA_DIF2_WMIN);
			}
		}
		if (par && skew_at(&o2, e1->thw, 0.0, &r, &z, &th, &gz))
			wedge_set(&wa, e1->nu, thS, th, &ma[gz ? 1 + (th != 0.0) : 0]);
		for (y = 0.0; e2->len - y > 1e-12; ) {
			double h2 = grid_step(&in, y), Z2[3], Z2m[3], z2, zE, rE, thE;
			double m1, m2, m2b, m3, b1[GA_NBAND], b2[GA_NBAND], t, v[GA_NBAND], d1, d2;
			int g2;
			if (y + h2 > e2->len) h2 = e2->len - y;
			z2 = y + 0.5 * h2;
			y += h2;
			if (z2 < Rv->zlo || z2 > Rv->zhi) continue;
			if (!skew_at(&o2, e1->thw, z2, &rE, &zE, &thE, &g2)) continue;
			edge_point(e2, z2, Z2);
			if (mid >= 0) edge_point(&em, z2, Z2m);
			graze_lift(e1, thE, g2, l1);
			if (joined && !gap_broken(g, e1, mid, l1, Z1, Z2, Z2m)) continue;
			if (!edge_open(g, e2, Z2) || !end_visible(g, e2, Z2, Rv) ||
			    !gap_visible(g, e1, e2, mid, Z1, Z2, Z2m, l1, l2))
				continue;
			if (!par) wedge_set(&wa, e1->nu, thS, thE, &ma[g2 ? 1 + (thE != 0.0) : 0]);
			wedge_beta(&wa, z1, zS, rS, zE, rE, &m1, &m2, b1);
			wedge_beta(&wb, z2, zF, rF, zR, rR, &m2b, &m3, b2);
			t = sdelay + (m1 + m2 + m3) / GA_C0;
			if (t >= g->duration) continue;
			for (k = 0; k < bd->ng; k++) {
				v[k] = coef * b1[k] * b2[k] / (m1 * m2 * m3) * h1 * h2;
				if (g1) v[k] *= 0.5 * lb[thF != 0.0][k];
				if (g2) v[k] *= 0.5 * la[thE != 0.0][k];
			}
			d1 = m1p + (z1 - zE) / m2;
			d2 = (z2 - zF) / m2 + (z2 - zR) / m3;
			dif_spread(g, dif, t,
			           fabs(d1 + ridge_shift(h1, m2) * o1.dz * d2) * h1 / GA_C0,
			           fabs(d2) * h2 / GA_C0, v, bd->ng, nlo, nhi);
			any = 1;
		}
	}
	return any;
}

static void amp_flush(ga_t *g, int si, double *band, const dif_end_t *Sv,
                      const dif_end_t *Rv, const double Z1[3], const double Z2[3],
                      double L, const double *fM, const dif_bands_t *bd, const double *x, int nlo, int nhi);

/* 1 本の経路族の波形 x (標本 nlo..nhi、標本ごとにバンドの組 bd の値) を band[] へ足す。バンド別の係数は最短経路の
 * 通過点 (Z1 = 音源側、Z2 = 受音点側の稜線の点) と展開した経路長 L で評価する :
 * 音源ゲイン・空気吸収・鏡面反射・音源の指向性 (実の音源から最初の点 —
 * 反射点か稜線 — への方向) */
static void dif_flush(ga_t *g, int si, double *band, const dif_end_t *Sv,
                      const dif_end_t *Rv, const double Z1[3], const double Z2[3],
                      int mid, const dif_bands_t *bd, const double *x, int nlo, int nhi)
{
	double fM[GA_NBAND], dS[3], dR[3], d12[3], L;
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
	amp_flush(g, si, band, Sv, Rv, Z1, Z2, L, fM, bd, x, nlo, nhi);
}

/* 展開した経路長 L と稜線の間の反射の係数 fM が決まったあとの共通部分 */
static void amp_flush(ga_t *g, int si, double *band, const dif_end_t *Sv,
                      const dif_end_t *Rv, const double Z1[3], const double Z2[3],
                      double L, const double *fM, const dif_bands_t *bd, const double *x, int nlo, int nhi)
{
	const double *sdir = NULL, *saim = NULL;
	double amp[GA_NBAND], fS[GA_NBAND], fR[GA_NBAND], dS[3], ce = 1.0;
	int b, nn, q;
	if (g->srcdir) {
		const double *a = g->srcdir + (size_t)si * GA_NBAND;
		for (b = 0; b < GA_NBAND; b++)
			if (a[b] < 1.0) { sdir = a; saim = g->srcaim + 3 * si; break; }
	}
	dS[0] = Z1[0] - Sv->p[0]; dS[1] = Z1[1] - Sv->p[1]; dS[2] = Z1[2] - Sv->p[2];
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
	for (q = 0; q < bd->ng; q++)
		for (nn = nlo; nn <= nhi; nn++) {
			const double v = x[(size_t)(nn - nlo) * bd->ng + q];
			if (v != 0.0)
				for (b = 0; b < GA_NBAND; b++)
					if (bd->mask[q] & (1u << b)) band[(size_t)b * g->nsamples + nn] += amp[b] * v;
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
	if (!s->img) return 0;
	if (w < GA_NWALL) {
		a = s->axis;
		if ((w & 1) ? (o->hi[a] < s->coord - GA_DIF_WALLEPS)
		            : (o->lo[a] > s->coord + GA_DIF_WALLEPS))
			return 0;
		return surf_live(g, w);
	}
	if (s->geom == geom) return 0;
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
	if (s->mesh) {                     /* 面の外接箱と重なるか */
		const double *bb = s->mesh->gbox + 6 * (size_t)s->grp;
		for (a = 0; a < 3; a++)
			if (bb[a] > o->hi[a] || bb[3 + a] < o->lo[a]) return 0;
		return surf_live(g, w);
	}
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

/* 稜線 e1 -> メッシュの面 s -> e2 (em = 鏡映した e2) の反射点が、面の外接箱に掛かりうるか。
 * 反射点は、両方の稜線の端どうしを結ぶ 4 本の反射点の凸包の中にある。面をまたぐ
 * 稜線は調べずに残す (面の数が多い室で、通らない組を先に除くため) */
static int mid_reach(const ga_surf_t *s, const ga_edge_t *e1, const ga_edge_t *em)
{
	const double *bb = s->mesh->gbox + 6 * (size_t)s->grp;
	double lo[3] = { 1e300, 1e300, 1e300 }, hi[3] = { -1e300, -1e300, -1e300 };
	int i, k;
	for (i = 0; i < 4; i++) {
		double P[3], Q[3], a, b;
		for (k = 0; k < 3; k++) {
			P[k] = e1->p0[k] + ((i & 1) ? e1->len * e1->e[k] : 0.0);
			Q[k] = em->p0[k] + ((i & 2) ? em->len * em->e[k] : 0.0);
		}
		a = ga_surf_front(s, P);
		b = -ga_surf_front(s, Q);
		if (a < 0.0 || b < 0.0 || a + b < 1e-9) return 1;
		for (k = 0; k < 3; k++) {
			const double x = P[k] + a / (a + b) * (Q[k] - P[k]);
			lo[k] = fmin(lo[k], x);
			hi[k] = fmax(hi[k], x);
		}
	}
	for (k = 0; k < 3; k++) if (lo[k] > bb[3 + k] || hi[k] < bb[k]) return 0;
	return 1;
}

/* 稜線 e1 -> (面 mid ->) e2 が自由空間を渡る経路になりうるか。同じ障害物の
 * 稜線は反射をはさむときだけ (はさまなければ凸形状の面に沿うか中を通る)。面に
 * 沿う経路は dif_integrate2 が数えるので除く */
static int gap_live(const ga_t *g, const ga_edge_t *e1, const ga_edge_t *e2, int mid)
{
	ga_edge_t em = *e2;
	dif_skew_t q;
	int any;
	/* 室の面に沿ってつながる対は dif_integrate2 の担当 (面の切れ目を渡る点だけこちら) */
	if (room_joined(g, e1, e2, mid, &any) && !any) return 0;
	if (mid < 0) {
		if (e1->geom >= 0 ? e1->geom == e2->geom : e1 == e2) return 0;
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
		if ((e1->geom < 0 && edge_on_surf(s, e1)) || (e2->geom < 0 && edge_on_surf(s, e2)))
			return 0;
		for (k = 0; k < 2; k++) {
			edge_point(e1, k ? e1->len : 0.0, P);
			if (ga_surf_front(s, P) > 1e-9) f1 = 1;
			edge_point(e2, k ? e2->len : 0.0, P);
			if (ga_surf_front(s, P) > 1e-9) f2 = 1;
		}
		if (!f1 || !f2) return 0;
		edge_mirror(g, e2, mid, &em);
		if (s->mesh && !mid_reach(s, e1, &em)) return 0;
		/* 障害物がその面に接していて面どうしがつながる対は dif_integrate2 の担当 */
		if (e1->geom >= 0 && e1->geom == e2->geom && mid_live(g, e1->geom, mid) &&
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
	double    z1, z2;           /* 最短経路の通過点 */
	dif_bands_t bd;             /* 面の吸音が同じバンドの組 (剛なら全バンドで 1 組) */
	int       nlo, nhi;         /* 結果の標本の範囲 (nhi < nlo = 何も届かない) */
	double   *x;                /* 波形 [nlo..nhi][組] */
	int       oom;              /* 1 = メモリ不足、2 = 刻みの数の上限を超えた */
	int       nch;              /* 3, 4 = 稜線の鎖 (chain_run)、0 = 1 次・2 次 */
	int       hop[3];           /* 鎖の区間 (ga_hop_t の番号) */
	double    zc[4];            /* 鎖の最短経路の通過点 (稜線の始点からの距離) */
} dif_task_t;

/* ── 3 次・4 次の回折 (平行な稜線の鎖、周波数領域) ──────────────────────
 *
 * 経路 Sv -> 稜線 1 -> ... -> 稜線 n -> Rv (n = 3, 4) は稜線に沿った n 重積分
 *   H(k) = 1/(4 pi) int..int prod_j [-nu_j/(4 pi) beta_j(z_{j-1}, z_j, z_{j+1})]
 *          prod_i [w_i exp(-i k m_i) / m_i] dz_1 .. dz_n
 * (w = 1/2 : 剛な面に沿う区間とかすめる区間 — 2 次と同じ)。beta_j は隣り合う 3 点
 * だけで決まるので、「直前の点と今の点」の組を状態にして順に送れば 1 区間あたり
 * N^3 で済む (時間領域で直接積分すると N^n)。周波数ごとに解き、最短経路の遅れを
 * 除いたなめらかなスペクトルを対数間隔の周波数で求めて補間し、逆 FFT する。
 *
 *   - 稜線は互いに平行 : 隣との位置関係 (距離 r と角) は z に依らず、楔の角の
 *     定数は稜線の組ごとに 1 つ。z は全部の稜線に共通の軸方向の座標。
 *   - 刻みは最短経路の点から離れるほど粗い。1 マスの中の位相の変化は sinc で
 *     平均する。
 *   - 影の境界に近い (phi -> 0) ときの beta の鋭い山は、eta についての原始関数
 *       int sin(phi) / (cosh(nu eta) - cos(phi)) d eta
 *         = (2 / nu) atan(tanh(nu eta / 2) / tan(phi / 2))
 *     でマスの中を平均する (山の幅が刻みより狭くても面積が合う)。
 *   - 間隔が他の区間よりずっと短い稜線の組 (薄い衝立の上面など) では、被積分関数が
 *     z_j = z_{j+1} に沿った細い尾根になる。位置の刻みで解像する代わりに、差
 *     d = z_{j+1} - z_j を積分変数にし (刻みは r を単位に細かい)、着いた位置を
 *     隣の 2 点へ 1 次補間で配る。
 *   - 最短経路より GA_CH_CYC1 周期以上遅れて届く部分は、GA_CH_CYC0 周期から
 *     なめらかに絞って省く (稜線の端の波のうち、遅れて届く小さい部分)。 */

#define GA_CH_NMAX   4          /* 次数の上限 */
#define GA_CH_FLO    2.0        /* 計算する最低・最高の周波数 [Hz] */
#define GA_CH_FHI    12000.0
#define GA_CH_PEROCT 10         /* 1 オクターブあたりの周波数の数 */
#define GA_CH_THIN   0.35       /* 区間がいちばん長い区間のこの割合より短ければ差で積分 */
#define GA_CH_DGROW  0.12       /* 差の刻み / sqrt(r^2 + d^2) */
#define GA_CH_DFINE 0.03       /* 同、影の境界に近い稜線が隣にあるときの d = 0 での刻み */
#define GA_CH_DMAX   300.0      /* 差の範囲 [r の倍数] */
#define GA_CH_CYC0   2.0        /* 絞り始め・終わりの遅れ [周期] */
#define GA_CH_CYC1   4.0
#define GA_CH_BATCH  64         /* 一度に積分して保持する鎖の数 (波形が長い) */
#define GA_CH_PATHS  20000      /* 音源・受音点 1 組あたりの経路の数の上限 */
#define GA_CH_NGRID  1000        /* 1 本の稜線・差の刻みの数の上限 */

/* 平行な 2 本の稜線をつなぐ区間 */
typedef struct {
	int    i, j;                /* 稜線の番号 */
	int    mid;                 /* 途中で反射する面 (-1 = なし) */
	int    gap;                 /* 1 = 自由空間、0 = 同じ障害物の面に沿う */
	double r;                   /* 稜線の間の距離 (展開後) */
	double thi, thj;            /* i から見た j の角、j から見た i の角 */
	int    si, sj;              /* 区間が沿う・かすめる i, j の面 (0, 1。-1 = なし) */
	double w;                   /* 1/2 の重み (面に沿う・かすめる) */
	double nf[3];               /* 面に沿う区間の面の外向き法線 */
	double l1[3], l2[3];        /* 自由空間 : 室の稜線の面をかすめる端の浮かし量 (graze_lift) */
	int    joined;              /* 自由空間 : 室の面の切れ目を渡る点だけ (gap_broken) */
} ga_hop_t;

/* e1 -> (mid ->) e2 が鎖の区間になるか。なれば h を埋めて 1。part = 1 は、面に沿って
 * つながる室の稜線の対のうち、面の切れ目を渡る点の分 (part = 0 が面に沿う分) */
static int hop_set(const ga_t *g, int i, int j, int mid, int part, ga_hop_t *h)
{
	const ga_edge_t *e1 = &g->edge[i], *e2 = &g->edge[j];
	ga_edge_t em = *e2;
	dif_line_t o1, o2;
	double ta, tb;
	int k, any, joined;

	if (!edge_parallel(e1, e2)) return 0;
	joined = room_joined(g, e1, e2, mid, &any);
	if (part && !(joined && any)) return 0;
	if (mid >= 0) {
		const ga_surf_t *s = &g->surf[mid];
		double na = (s->axis >= 0) ? e1->e[s->axis] : dot3(e1->e, s->n);
		/* 稜線に平行な面だけ (室のメッシュは座標が丸めてある) */
		if (fabs(na) > 1e-9 && fabs(na) * e1->len > fmax(e1->tol, e2->tol)) return 0;
		edge_mirror(g, e2, mid, &em);
	}
	h->i = i; h->j = j; h->mid = mid;
	h->joined = part;
	if (!part && (i != j || mid >= 0) && e1->geom == e2->geom &&
	    (e1->geom < 0 ? joined : (mid < 0 || mid_live(g, e1->geom, mid))) &&
	    edge_on_face(e1, &em, &o2, &ta) && edge_on_face(&em, e1, &o1, &tb)) {
		h->gap = 0;
		h->r = o2.r0;
		h->thi = ta; h->thj = tb;
		h->si = (ta != 0.0); h->sj = (tb != 0.0);
		h->w = 0.5;
		for (k = 0; k < 3; k++)
			h->nf[k] = (ta == 0.0) ? e1->nA[k]
			         : sin(e1->thw) * e1->tA[k] - cos(e1->thw) * e1->nA[k];
		return h->r > 1e-9;
	}
	if (!g->diffraction_gap || !gap_live(g, e1, e2, mid)) return 0;
	{
		dif_skew_t q;
		double r, z;
		int g1, g2;
		skew_set(e1, &em, &q);
		if (!skew_at(&q, e1->thw, 0.0, &h->r, &z, &h->thi, &g1)) return 0;
		skew_set(&em, e1, &q);
		if (!skew_at(&q, e2->thw, 0.0, &r, &z, &h->thj, &g2)) return 0;
		h->gap = 1;
		h->w = (g1 ? 0.5 : 1.0) * (g2 ? 0.5 : 1.0);
		h->si = g1 ? (h->thi != 0.0) : -1;
		h->sj = g2 ? (h->thj != 0.0) : -1;
		h->nf[0] = h->nf[1] = h->nf[2] = 0.0;
		graze_lift(e1, h->thi, g1, h->l1);
		graze_lift(e2, h->thj, g2, h->l2);
	}
	return 1;
}

/* 鎖の区間 h の点 Z1 -> Z2 が通るか */
static int hop_visible(const ga_t *g, const ga_hop_t *h, const double Z1[3], const double Z2[3],
                       const double Z2m[3])
{
	const ga_edge_t *e1 = &g->edge[h->i], *e2 = &g->edge[h->j];
	if (!h->gap) return mid_visible(g, e1, h->mid, h->nf, Z1, Z2);
	if (h->joined && !gap_broken(g, e1, h->mid, h->l1, Z1, Z2, Z2m)) return 0;
	return gap_visible(g, e1, e2, h->mid, Z1, Z2, Z2m, h->l1, h->l2);
}

/* 作業領域 (1 本の鎖・1 組の刻みぶん) をまとめて確保する簡単な積み上げ */
typedef struct { double *p; size_t n, cap; } ch_pool_t;

static double *pool_get(ch_pool_t *a, size_t n)
{
	double *q;
	if (a->n + n > a->cap) return NULL;
	q = a->p + a->n;
	a->n += n;
	return q;
}

/* 1 本の稜線 (節) の刻みと、前後の区間の量 */
typedef struct {
	const ga_edge_t *e;
	double zo, sg;              /* 共通の座標 z = zo + sg x (稜線の始点からの距離) */
	double lo, hi;              /* 使う範囲 (共通の座標) */
	double a;                   /* 最短経路の通過点 */
	double thin_, thout;        /* 前・後の角 */
	double atol;                /* その丸めの幅 (室の稜線の鎖だけ。他は 0) */
	int    n;                   /* 位置の刻み */
	double z[GA_CH_NGRID], h[GA_CH_NGRID], ex[GA_CH_NGRID];
	double open[GA_CH_NGRID];   /* 0/1 : 点が埋まっていない・端から見える */
	int    m, x;                /* 前・後の添字の数 */
	double *Ai, *mi, *Di;       /* [n][m] exp(nu asinh(u) / 2), 距離, d 距離/dz */
	double *Ao, *mo, *Do;       /* [n][x] */
	double *Ei, *Eo;            /* [n][m][2], [n][x][2] : 積分変数のマスの両端での asinh(u) */
	double *T;                  /* beta の表 [n][m][x] (n に依らないときは [m][x]) */
	int    tn;                  /* T の先頭の次元 (n か 1) */
	double *D;                  /* 状態 [n][m] 複素 */
} ch_node_t;

typedef struct {
	double r, w;
	int    thin;                /* 1 = 差で積分 */
	double kap;                 /* thin : 着いた先から先の経路長の傾き (最短経路の点) */
	int    n;                   /* 差の刻み */
	double d[GA_CH_NGRID], h[GA_CH_NGRID];
	double *vis;                /* [前の n][後の n か差の n] 0/1 */
} ch_link_t;

/* beta(eta) の、eta が e0 から e1 まで動くマスの平均 (ex = exp(nu eta / 2) は
 * マスの中央での値、sp, cp = sin, cos(phi / 2)、wt[組] = 項の重み (剛なら 1))
 * x (-nu / (4 pi)) を、組ごとに T[組 x stride] へ入れる。山が
 * マスより狭いときは原始関数の差で求める。マスは積分変数で隙間も重なりも無く
 * 並ぶので、山がどのマスに落ちても面積が合う */
static void chain_beta(double nu, const double *sp, const double *cp, double (*wt)[4], int ng,
                       double ex, double e0, double e1, double *T, size_t stride)
{
	const double de = e1 - e0, sh = 0.5 * (ex - 1.0 / ex);   /* sinh(nu eta / 2) */
	double b[GA_NBAND];
	int k, q;
	for (q = 0; q < ng; q++) b[q] = 0.0;
	for (k = 0; k < 4; k++) {
		double v;
		if (fabs(sp[k]) < 1e-9) continue;      /* 境界の上 : 両側の平均 0 */
		if (nu * de > fabs(sp[k])) {
			const double t = cp[k] / sp[k];
			v = 2.0 / (nu * de) * (atan(tanh(0.5 * nu * e1) * t)
			                       - atan(tanh(0.5 * nu * e0) * t));
		}
		else v = sp[k] * cp[k] / (sh * sh + sp[k] * sp[k]);
		for (q = 0; q < ng; q++) b[q] += wt[q][k] * v;
	}
	for (q = 0; q < ng; q++) T[q * stride] = -nu / (4.0 * GA_PI) * b[q];
}

/* 節の楔が影・反射の境界にどれだけ近いか : min |sin(phi / 2)| */
static double chain_edge(const ch_node_t *q)
{
	double v = 1.0;
	int s1, s2;
	for (s1 = -1; s1 <= 1; s1 += 2)
		for (s2 = -1; s2 <= 1; s2 += 2) {
			double a = fabs(sin(0.5 * q->e->nu * (GA_PI + s1 * q->thin_ + s2 * q->thout)));
			if (a < v) v = a;
		}
	return v;
}

static double ch_asinh(double u)
{
	return (u < 0.0) ? -log(sqrt(u * u + 1.0) - u) : log(sqrt(u * u + 1.0) + u);
}

static double ch_sinc(double x)
{
	return (fabs(x) < 1e-4) ? 1.0 - x * x / 6.0 : sin(x) / x;
}

/* 位置の刻み : a から両側へ、刻み = gr sqrt(w^2 + 距離^2)。最短経路より lam x CYC1 以上
 * 長い所 (展開した直線での下限) で止める */
static int chain_grid(ch_node_t *q, double w, double gr, double Sa, double Sb,
                      double zS, double zR, double m0, double lam)
{
	int side, n = 0, i, j;
	for (side = -1; side <= 1; side += 2) {
		const double L = (side < 0) ? q->a - q->lo : q->hi - q->a;
		double u = 0.0;
		int n0 = n;
		while (L - u > 1e-12) {
			double h = gr * sqrt(w * w + u * u), z;
			if (u + 1.5 * h > L) h = L - u;    /* 端の小さい切れ端を作らない */
			z = q->a + side * (u + 0.5 * h);
			if (sqrt(Sa * Sa + (z - zS) * (z - zS)) + sqrt(Sb * Sb + (z - zR) * (z - zR))
			    - m0 > GA_CH_CYC1 * lam)
				break;
			if (n >= GA_CH_NGRID) return 1;
			q->z[n] = z; q->h[n] = h;
			n++;
			u += h;
		}
		if (side < 0)                          /* 昇順に並べる */
			for (i = n0, j = n - 1; i < j; i++, j--) {
				double t = q->z[i]; q->z[i] = q->z[j]; q->z[j] = t;
				t = q->h[i]; q->h[i] = q->h[j]; q->h[j] = t;
			}
	}
	q->n = n;
	return 0;
}

/* 最短経路の長さ (通過点が節 k の刻みの各点のとき) - m0 を ex へ */
static void chain_excess(ch_node_t *nd, const ch_link_t *lk, int n, double rS, double zS,
                         double rR, double zR, double m0, double *work)
{
	double *fw = work, *bw = work + GA_CH_NGRID, *t = bw + GA_CH_NGRID;
	int k, p, q, dir;
	for (dir = 0; dir < 2; dir++) {
		double *c = dir ? bw : fw;
		for (k = dir ? n - 1 : 0; k >= 0 && k < n; k += dir ? -1 : 1) {
			ch_node_t *b = &nd[k];
			if (k == (dir ? n - 1 : 0)) {
				const double r = dir ? rR : rS, z0 = dir ? zR : zS;
				for (p = 0; p < b->n; p++)
					c[p] = sqrt(r * r + (b->z[p] - z0) * (b->z[p] - z0));
			}
			else {
				const ch_node_t *a = &nd[dir ? k + 1 : k - 1];
				const double r = lk[dir ? k + 1 : k].r;
				memcpy(t, c, (size_t)a->n * sizeof(double));
				for (p = 0; p < b->n; p++) {
					double best = 1e30;
					for (q = 0; q < a->n; q++) {
						/* 相手の 1 マスの中では最も近い点まで寄れる */
						double d = fabs(b->z[p] - a->z[q]) - 0.5 * a->h[q], v;
						if (d < 0.0) d = 0.0;
						v = t[q] + sqrt(r * r + d * d);
						if (v < best) best = v;
					}
					c[p] = best;
				}
			}
			for (p = 0; p < b->n; p++) b->ex[p] = (dir ? b->ex[p] : -m0) + c[p];
		}
	}
}

/* バンドの組 q のスペクトルが周波数 f で要るか。バンドの重み (ga_synth.c) は隣の
 * バンドの中心で 0 になるので、その外は要らない (補間に使う 3 点ぶんの余裕を持つ) */
static int chain_need(const dif_bands_t *bd, int q, double f, double lstep)
{
	const double mg = exp(3.0 * lstep);
	int b;
	for (b = 0; b < GA_NBAND; b++) {
		const double fc = GA_BAND_F0 * (double)(1 << b);
		if ((bd->mask[q] & (1u << b)) && (b == 0 || f * mg > 0.5 * fc) &&
		    (b == GA_NBAND - 1 || f < 2.0 * fc * mg))
			return 1;
	}
	return 0;
}

/* 計算しなかった周波数を、そこを計算した別の組のスペクトルに比例させて埋める。
 * バンドの重みが 0 の所なので値そのものは結果に出ないが、一定値で延ばすと波形が
 * 発火前へにじみ、そこを切るとバンドの中まで数 dB 狂う */
static void chain_fill(const dif_bands_t *bd, double *Hr, double *Hi, int NF, double lstep)
{
	int q, dir;
	for (q = 0; q < bd->ng; q++)
		for (dir = -1; dir <= 1; dir += 2) {
			int i = (dir > 0) ? 0 : NF - 1, r = -1;
			/* 計算した範囲の、dir の側の端 (範囲は組の中で途切れることもある) */
			while (i >= 0 && i < NF && !chain_need(bd, q, GA_CH_FLO * exp(lstep * i), lstep)) i += dir;
			for (i += dir; i >= 0 && i < NF; i += dir) {
				const double f = GA_CH_FLO * exp(lstep * i), f0 = GA_CH_FLO * exp(lstep * (i - dir));
				const size_t c = (size_t)q * NF + i, c0 = c - dir;
				double ar, ai, br, bi, d;
				size_t e;
				if (chain_need(bd, q, f, lstep)) continue;
				if (r < 0 || !chain_need(bd, r, f, lstep) || !chain_need(bd, r, f0, lstep))
					for (r = 0; r < bd->ng; r++)
						if (chain_need(bd, r, f, lstep) && chain_need(bd, r, f0, lstep)) break;
				Hr[c] = Hr[c0]; Hi[c] = Hi[c0];
				if (r >= bd->ng) { r = -1; continue; }
				e = (size_t)r * NF + i;
				ar = Hr[e]; ai = Hi[e]; br = Hr[e - dir]; bi = Hi[e - dir];
				d = br * br + bi * bi;
				if (!(d > 0.0)) continue;
				Hr[c] = (Hr[c0] * (ar * br + ai * bi) - Hi[c0] * (ai * br - ar * bi)) / d;
				Hi[c] = (Hi[c0] * (ar * br + ai * bi) + Hr[c0] * (ai * br - ar * bi)) / d;
			}
		}
}

/* 1 本の鎖。バンドの組ごとのスペクトルを作り、逆 FFT して波形を tk->x に入れる。
 * 戻り値 0 = 何も届かない、1 = 届いた、-1 = メモリ不足、-2 = 刻みの数の上限 */
static int chain_run(const ga_t *g, const ga_hop_t *hop, dif_task_t *tk, double sdelay)
{
	/* 周波数の組ごとの刻みの細かさ (高域ほど細かく、範囲は狭い) */
	static const double gf[4] = { 250.0, 1000.0, 4000.0, 1e30 };
	static const double gg[4] = { 0.10, 0.08, 0.065, 0.05 };
	const int n = tk->nch, ng = tk->bd.ng;
	const int NF = (int)ceil(GA_CH_PEROCT * log(GA_CH_FHI / GA_CH_FLO) / log(2.0)) + 1;
	const double lstep = log(GA_CH_FHI / GA_CH_FLO) / (NF - 1);
	ch_node_t *nd;
	ch_link_t *lk;              /* lk[k] : 節 k-1 と節 k の間 (1..n-1) */
	ch_pool_t po;
	double *Hr, *Hi, work[3 * GA_CH_NGRID], loss[GA_NBAND];
	double zS, rS, thS, zR, rR, thR, s, m0, rmax, Sa[GA_CH_NMAX], ax[3], O[3];
	int k, p, m, x, i, fi, grp, qb, rc = 0, any = 0;

	nd = (ch_node_t *)calloc(GA_CH_NMAX, sizeof(ch_node_t));
	lk = (ch_link_t *)calloc(GA_CH_NMAX, sizeof(ch_link_t));
	Hr = (double *)calloc(2 * (size_t)NF * ng, sizeof(double));
	memset(&po, 0, sizeof(po));
	if (!nd || !lk || !Hr) { rc = -1; goto done; }
	Hi = Hr + (size_t)NF * ng;       /* [組][周波数] */

	/* 幾何 : 共通の軸 = 最初の稜線の向き */
	nd[0].e = tk->e1;
	for (k = 1; k < n; k++) nd[k].e = &g->edge[hop[tk->hop[k - 1]].j];
	memcpy(ax, nd[0].e->e, sizeof(ax));
	memcpy(O, nd[0].e->p0, sizeof(O));
	for (k = 0; k < n; k++) {
		const ga_edge_t *e = nd[k].e;
		double l0, l1, d[3];
		for (i = 0; i < 3; i++) d[i] = e->p0[i] - O[i];
		nd[k].zo = dot3(d, ax);
		nd[k].sg = (dot3(e->e, ax) < 0.0) ? -1.0 : 1.0;
		l0 = 0.0; l1 = e->len;
		if (k == 0) { l0 = fmax(l0, tk->Sv.zlo); l1 = fmin(l1, tk->Sv.zhi); }
		if (k == n - 1) { l0 = fmax(l0, tk->Rv.zlo); l1 = fmin(l1, tk->Rv.zhi); }
		if (l1 - l0 < 1e-9) goto done;
		nd[k].lo = nd[k].zo + nd[k].sg * ((nd[k].sg > 0.0) ? l0 : l1);
		nd[k].hi = nd[k].zo + nd[k].sg * ((nd[k].sg > 0.0) ? l1 : l0);
	}
	edge_local(nd[0].e, tk->Sv.p, &zS, &rS, &thS);
	edge_local(nd[n - 1].e, tk->Rv.p, &zR, &rR, &thR);
	if (rS < 1e-9 || rR < 1e-9) goto done;
	if (thS > nd[0].e->thw + 1e-12 || thR > nd[n - 1].e->thw + 1e-12) goto done;
	if (thS > nd[0].e->thw) thS = nd[0].e->thw;
	if (thR > nd[n - 1].e->thw) thR = nd[n - 1].e->thw;
	zS = nd[0].zo + nd[0].sg * zS;
	zR = nd[n - 1].zo + nd[n - 1].sg * zR;
	nd[0].thin_ = thS;
	nd[n - 1].thout = thR;
	rmax = (rS > rR) ? rS : rR;
	for (k = 1; k < n; k++) {
		const ga_hop_t *h = &hop[tk->hop[k - 1]];
		lk[k].r = h->r; lk[k].w = h->w;
		nd[k - 1].thout = h->thi; nd[k].thin_ = h->thj;
		if (h->r > rmax) rmax = h->r;
	}
	for (k = 0; k < n; k++) {
		nd[k].atol = 0.0;
		if (k > 0 && k < n - 1)
			nd[k].atol = fmax(nd[k].e->tol, fmax(nd[k - 1].e->tol, nd[k + 1].e->tol))
			           * (1.0 / lk[k].r + 1.0 / lk[k + 1].r);
	}
	for (k = 1; k < n; k++) lk[k].thin = (lk[k].r < GA_CH_THIN * rmax);
	Sa[0] = rS;
	for (k = 1; k < n; k++) Sa[k] = Sa[k - 1] + lk[k].r;
	s = Sa[n - 1] + rR;

	/* 最短経路 (凸関数 — 交互に最小化) */
	for (k = 0; k < n; k++) {
		double z = zS + (zR - zS) * Sa[k] / s;
		nd[k].a = fmin(fmax(z, nd[k].lo), nd[k].hi);
	}
	for (i = 0; i < 2000; i++) {
		double ch = 0.0;
		for (k = 0; k < n; k++) {
			double r1 = k ? lk[k].r : rS, r2 = (k < n - 1) ? lk[k + 1].r : rR;
			double z1 = k ? nd[k - 1].a : zS, z2 = (k < n - 1) ? nd[k + 1].a : zR;
			double z = (z1 * r2 + z2 * r1) / (r1 + r2);
			z = fmin(fmax(z, nd[k].lo), nd[k].hi);
			ch += fabs(z - nd[k].a);
			nd[k].a = z;
		}
		if (ch < 1e-13) break;
	}
	m0 = sqrt(rS * rS + (nd[0].a - zS) * (nd[0].a - zS))
	   + sqrt(rR * rR + (nd[n - 1].a - zR) * (nd[n - 1].a - zR));
	for (k = 1; k < n; k++) {
		double d = nd[k].a - nd[k - 1].a, z2 = (k < n - 1) ? nd[k + 1].a : zR;
		double r2 = (k < n - 1) ? lk[k + 1].r : rR;
		m0 += sqrt(lk[k].r * lk[k].r + d * d);
		d = nd[k].a - z2;
		lk[k].kap = d / sqrt(r2 * r2 + d * d);
	}
	if (sdelay + m0 / GA_C0 >= g->duration) goto done;
	for (k = 0; k < n; k++) tk->zc[k] = nd[k].sg * (nd[k].a - nd[k].zo);
	for (qb = 0; qb < ng; qb++) loss[qb] = 1.0;
	for (k = 1; k < n; k++) {          /* 面に沿う・かすめる区間の吸音 */
		const ga_hop_t *h = &hop[tk->hop[k - 1]];
		const double d = nd[k].a - nd[k - 1].a, l = sqrt(lk[k].r * lk[k].r + d * d);
		const ga_edge_t *a = nd[k - 1].e, *b = nd[k].e;
		for (qb = 0; qb < ng; qb++) {
			const int bn = tk->bd.rb[qb];
			if (!h->gap)
				loss[qb] *= sqrt(graze_loss(g, a, h->si, bn, l) * graze_loss(g, b, h->sj, bn, l));
			else {
				if (h->si >= 0) loss[qb] *= graze_loss(g, a, h->si, bn, fmin(l, a->wd[h->si]));
				if (h->sj >= 0) loss[qb] *= graze_loss(g, b, h->sj, bn, fmin(l, b->wd[h->sj]));
			}
		}
	}

	/* 刻みは周波数の組ごと */
	for (fi = 0, grp = 0; grp < 4; grp++) {
		const double f0 = GA_CH_FLO * exp(lstep * fi), lam = GA_C0 / f0;
		const double lamhi = GA_C0 / fmin(gf[grp], GA_CH_FHI);
		size_t need = 0;
		int fend = fi;
		while (fend < NF && GA_CH_FLO * exp(lstep * fend) < gf[grp]) fend++;
		if (fend == fi) continue;
		for (k = 0; k < n; k++) {
			double w1 = rR, w2 = rS;
			for (i = k + 1; i < n; i++) if (!lk[i].thin) { w1 = lk[i].r; break; }
			for (i = k; i >= 1; i--) if (!lk[i].thin) { w2 = lk[i].r; break; }
			/* 中央の刻みは、隣までの距離とフレネル半径の両方を解像する */
			w1 = fmin(0.5 * fmin(w1, w2), 2.0 * sqrt(lamhi * Sa[k] * (s - Sa[k]) / s));
			if (chain_grid(&nd[k], w1, gg[grp], Sa[k], s - Sa[k],
			               zS, zR, m0, lam)) { rc = -2; goto done; }
			if (nd[k].n == 0) goto done;
		}
		chain_excess(nd, lk, n, rS, zS, rR, zR, m0, work);
		for (k = 1; k < n; k++) {              /* 差の刻み (対称) */
			ch_link_t *l = &lk[k];
			double u = 0.0, um = GA_CH_DMAX * l->r;
			double g0 = GA_CH_DGROW;
			if (!l->thin) continue;
			/* 影の境界に近いと beta の山が d を r / (隣の区間) 倍に縮めて並ぶので、
			 * 位置の刻みと釣り合うように d も細かくする */
			if (fmin(chain_edge(&nd[k - 1]), chain_edge(&nd[k])) < 0.1) {
				const double rn = fmax((k > 1) ? lk[k - 1].r : rS, (k < n - 1) ? lk[k + 1].r : rR);
				g0 = fmin(GA_CH_DFINE, 0.15 * sqrt(lamhi * Sa[k] * (s - Sa[k]) / s) / rn);
			}
			g0 = fmin(g0, 0.2 * sqrt(lamhi / l->r));   /* フレネル半径も解像する */
			/* 差が d の経路は、最短より sqrt(r^2+d^2) - r - |kap| d だけ長い */
			for (l->n = 0; u < um; ) {
				double h = g0 * l->r + GA_CH_DGROW * (sqrt(l->r * l->r + u * u) - l->r);
				double v = u + 0.5 * h;
				if (sqrt(l->r * l->r + v * v) - l->r - fabs(l->kap) * v > GA_CH_CYC1 * lam)
					break;
				if (2 * (l->n + 1) > GA_CH_NGRID) { rc = -2; goto done; }
				l->d[l->n] = v; l->h[l->n] = h;
				l->n++;
				u += h;
			}
			for (i = 0; i < l->n; i++) {
				l->d[l->n + i] = -l->d[i];
				l->h[l->n + i] = l->h[i];
			}
			l->n *= 2;
		}
		for (k = 0; k < n; k++) {
			ch_node_t *q = &nd[k];
			q->m = (k == 0) ? 1 : lk[k].thin ? lk[k].n : nd[k - 1].n;
			q->x = (k == n - 1) ? 1 : lk[k + 1].thin ? lk[k + 1].n : nd[k + 1].n;
			q->tn = (k > 0 && k < n - 1 && lk[k].thin && lk[k + 1].thin) ? 1 : q->n;
			need += (size_t)q->n * (3 * (size_t)q->m + 3 * (size_t)q->x + 4 * (size_t)q->m
			        + 4 * (size_t)q->x) + (size_t)q->tn * q->m * q->x * ng
			      + (size_t)q->n * q->x + 8 * (size_t)(q->x + q->m);
		}
		if (need > po.cap) {
			free(po.p);
			po.p = (double *)malloc(need * sizeof(double));
			po.cap = po.p ? need : 0;
			if (!po.p) { rc = -1; goto done; }
		}
		po.n = 0;

		/* 可視性と区間の量 */
		for (k = 0; k < n; k++) {
			ch_node_t *q = &nd[k];
			int live = 0;
			for (p = 0; p < q->n; p++) {
				double Z[3], y = q->sg * (q->z[p] - q->zo);
				edge_point(q->e, y, Z);
				q->open[p] = edge_open(g, q->e, Z) &&
				             (k > 0 || end_visible(g, q->e, Z, &tk->Sv)) &&
				             (k < n - 1 || end_visible(g, q->e, Z, &tk->Rv));
				if (q->open[p] != 0.0) live = 1;
			}
			if (!live) goto next;
		}
		for (k = 1; k < n; k++) {
			const ga_hop_t *h = &hop[tk->hop[k - 1]];
			const ch_node_t *a = &nd[k - 1], *b = &nd[k];
			ch_link_t *l = &lk[k];
			ga_edge_t em = *b->e;
			int live = 0;
			if (h->mid >= 0) edge_mirror(g, b->e, h->mid, &em);
			l->vis = pool_get(&po, (size_t)a->n * a->x);
			for (p = 0; p < a->n; p++) {
				double Z1[3], Z2[3], Z2m[3];
				edge_point(a->e, a->sg * (a->z[p] - a->zo), Z1);
				for (x = 0; x < a->x; x++) {
					double z2 = l->thin ? a->z[p] + l->d[x] : b->z[x], y;
					int v = 0;
					if (a->open[p] != 0.0 && z2 >= b->lo && z2 <= b->hi) {
						y = b->sg * (z2 - b->zo);
						edge_point(&em, y, Z2m);
						edge_point(b->e, y, Z2);
						v = hop_visible(g, h, Z1, Z2, Z2m);
					}
					l->vis[(size_t)p * a->x + x] = v;
					if (v) live = 1;
				}
			}
			if (!live) goto next;
		}
		for (k = 0; k < n; k++) {
			ch_node_t *q = &nd[k];
			const double nu = q->e->nu;
			double sp[4], cp[4], wt[GA_NBAND][4];
			int s1, s2;
			{
				const double r1 = k ? lk[k].r : rS, d1 = q->a - (k ? nd[k - 1].a : zS);
				const double r2 = (k < n - 1) ? lk[k + 1].r : rR;
				const double d2 = q->a - ((k < n - 1) ? nd[k + 1].a : zR);
				wmat_t mt;
				wedge_mat(g, q->e, &tk->bd, &mt);
				mat_path(q->e, r1, d1, r2, d2, &mt);
				if (k > 0 && hop[tk->hop[k - 1]].sj >= 0) mt.hard[hop[tk->hop[k - 1]].sj] = 1;
				if (k < n - 1 && hop[tk->hop[k]].si >= 0) mt.hard[hop[tk->hop[k]].si] = 1;
				for (qb = 0; qb < ng; qb++)     /* 剛なら 1 */
					wedge_weight(&mt, qb, q->e->thw, q->thin_, q->thout, wt[qb]);
			}
			for (s1 = -1, i = 0; s1 <= 1; s1 += 2)
				for (s2 = -1; s2 <= 1; s2 += 2, i++) {
					const double a = 0.5 * nu * (GA_PI + s1 * q->thin_ + s2 * q->thout);
					sp[i] = sin(a);
					cp[i] = cos(a);
					/* 同じ高さの 2 つの上面を渡る・向かい合う面の間を往復する鎖は、影・
					 * 反射の境界に厳密に載る (項は 0)。室のメッシュの座標の丸めで片側へ
					 * 倒れると数 dB 狂うので、丸めの幅の中なら境界の上とみなす */
					if (q->atol > 0.0 && fabs(sp[i]) < 0.5 * nu * q->atol) {
						sp[i] = 0.0;
						cp[i] = (cp[i] < 0.0) ? -1.0 : 1.0;
					}
				}
			q->Ai = pool_get(&po, (size_t)q->n * q->m);
			q->mi = pool_get(&po, (size_t)q->n * q->m);
			q->Di = pool_get(&po, (size_t)q->n * q->m);
			q->Ao = pool_get(&po, (size_t)q->n * q->x);
			q->mo = pool_get(&po, (size_t)q->n * q->x);
			q->Do = pool_get(&po, (size_t)q->n * q->x);
			q->Ei = pool_get(&po, 2 * (size_t)q->n * q->m);
			q->Eo = pool_get(&po, 2 * (size_t)q->n * q->x);
			q->D = pool_get(&po, 2 * (size_t)q->n * q->m);
			q->T = pool_get(&po, (size_t)q->tn * q->m * q->x * ng);
			for (p = 0; p < q->n; p++) {
				for (m = 0; m < q->m; m++) {
					const double r = (k == 0) ? rS : lk[k].r;
					const double d = (k == 0) ? q->z[p] - zS
					               : lk[k].thin ? lk[k].d[m] : q->z[p] - nd[k - 1].z[m];
					const size_t c = (size_t)p * q->m + m;
					q->mi[c] = sqrt(r * r + d * d);
					q->Di[c] = d / q->mi[c];
					q->Ai[c] = exp(0.5 * nu * ch_asinh(d / r));
					{       /* 積分変数は、差で積分する区間なら差、他は位置 */
						const double h = 0.5 * ((k > 0 && lk[k].thin) ? lk[k].h[m] : q->h[p]);
						q->Ei[2 * c] = ch_asinh((d - h) / r);
						q->Ei[2 * c + 1] = ch_asinh((d + h) / r);
					}
				}
				for (x = 0; x < q->x; x++) {
					const double r = (k == n - 1) ? rR : lk[k + 1].r;
					const double d = (k == n - 1) ? q->z[p] - zR
					               : lk[k + 1].thin ? -lk[k + 1].d[x]
					                                : q->z[p] - nd[k + 1].z[x];
					const size_t c = (size_t)p * q->x + x;
					q->mo[c] = sqrt(r * r + d * d);
					q->Do[c] = d / q->mo[c];
					q->Ao[c] = exp(0.5 * nu * ch_asinh(d / r));
					{       /* 位置で積分し、後ろの区間も位置で決まるときだけ動く */
						const int mv = !(k > 0 && lk[k].thin) && !(k < n - 1 && lk[k + 1].thin);
						const double h = mv ? 0.5 * q->h[p] : 0.0;
						q->Eo[2 * c] = ch_asinh((d - h) / r);
						q->Eo[2 * c + 1] = ch_asinh((d + h) / r);
					}
				}
			}
			for (p = 0; p < q->tn; p++)
				for (m = 0; m < q->m; m++) {
					const size_t ci = (size_t)p * q->m + m;
					for (x = 0; x < q->x; x++) {
						const size_t co = (size_t)p * q->x + x;
						chain_beta(nu, sp, cp, wt, ng, q->Ai[ci] * q->Ao[co],
						           q->Ei[2 * ci] + q->Eo[2 * co],
						           q->Ei[2 * ci + 1] + q->Eo[2 * co + 1],
						           q->T + ((size_t)p * q->m + m) * q->x + x,
						           (size_t)q->tn * q->m * q->x);
					}
				}
		}

		/* 周波数ごとに鎖を送る */
		for (; fi < fend; fi++) {
			const double f = GA_CH_FLO * exp(lstep * fi), kw = 2.0 * GA_PI * f / GA_C0;
			const size_t mark = po.n;
			for (qb = 0; qb < ng; qb++) {
				double sr = 0.0, si = 0.0;
				if (!chain_need(&tk->bd, qb, f, lstep)) continue;
				for (k = 0; k < n; k++) memset(nd[k].D, 0, 2 * (size_t)nd[k].n * nd[k].m * sizeof(double));
				for (p = 0; p < nd[0].n; p++) {
					const double a = kw * (nd[0].mi[p] - m0);
					if (nd[0].open[p] == 0.0) continue;
					nd[0].D[2 * p] = cos(a) / nd[0].mi[p];
					nd[0].D[2 * p + 1] = -sin(a) / nd[0].mi[p];
				}
				for (k = 0; k < n; k++) {
					ch_node_t *q = &nd[k];
					const int tin = (k > 0 && lk[k].thin), tout = (k < n - 1 && lk[k + 1].thin);
					double *Xr, *Xi, *bs, *bc;
					po.n = mark;
					Xr = pool_get(&po, q->x); Xi = pool_get(&po, q->x);
					bs = pool_get(&po, q->x); bc = pool_get(&po, q->x);
					for (p = 0; p < q->n; p++) {
						const double cyc = q->ex[p] * f / GA_C0;
						const double hh = 0.5 * kw * q->h[p];
						double tap = 1.0;
						if (q->open[p] == 0.0 || cyc >= GA_CH_CYC1) continue;
						if (cyc > GA_CH_CYC0)
							tap = 0.5 + 0.5 * cos(GA_PI * (cyc - GA_CH_CYC0) / (GA_CH_CYC1 - GA_CH_CYC0));
						if (!tin) tap *= q->h[p];
						for (x = 0; x < q->x; x++) Xr[x] = Xi[x] = 0.0;
						if (!tin && !tout)
							for (x = 0; x < q->x; x++) {
								bs[x] = sin(hh * q->Do[(size_t)p * q->x + x]);
								bc[x] = cos(hh * q->Do[(size_t)p * q->x + x]);
							}
						for (m = 0; m < q->m; m++) {
							const size_t c = (size_t)p * q->m + m;
							const double *T = q->T + (size_t)qb * q->tn * q->m * q->x
							                + ((q->tn == 1) ? (size_t)m : c) * q->x;
							double dr = q->D[2 * c] * tap, di = q->D[2 * c + 1] * tap;
							if (dr == 0.0 && di == 0.0) continue;
							if (!tin && !tout) {
								const double am = hh * q->Di[c], as = sin(am), ac = cos(am);
								const double *Do = q->Do + (size_t)p * q->x;
								for (x = 0; x < q->x; x++) {
									const double a = am + hh * Do[x];
									const double sn = as * bc[x] + ac * bs[x];
									const double v = T[x] * ((fabs(a) < 1e-4) ? 1.0 : sn / a);
									Xr[x] += dr * v; Xi[x] += di * v;
								}
							}
							else {
								if (!tin) {
									const double v = ch_sinc(hh * (q->Di[c] + lk[k + 1].kap));
									dr *= v; di *= v;
								}
								for (x = 0; x < q->x; x++) { Xr[x] += dr * T[x]; Xi[x] += di * T[x]; }
							}
						}
						if (k == n - 1) {
							const double a = kw * q->mo[p], c = cos(a) / q->mo[p], d = -sin(a) / q->mo[p];
							sr += Xr[0] * c - Xi[0] * d;
							si += Xr[0] * d + Xi[0] * c;
							continue;
						}
						for (x = 0; x < q->x; x++) {
							const size_t co = (size_t)p * q->x + x;
							ch_node_t *t = &nd[k + 1];
							const ch_link_t *l = &lk[k + 1];
							double a, c, d, vr, vi;
							if (l->vis[co] == 0.0) continue;
							a = kw * q->mo[co];
							c = l->w * cos(a) / q->mo[co]; d = -l->w * sin(a) / q->mo[co];
							vr = Xr[x] * c - Xi[x] * d;
							vi = Xr[x] * d + Xi[x] * c;
							if (!tout) {
								t->D[2 * ((size_t)x * t->m + p)] = vr;
								t->D[2 * ((size_t)x * t->m + p) + 1] = vi;
							}
							else {
								/* 着いた位置を隣の 2 点へ配る。先の経路の位相の傾き kap を
								 * 戻してから補間する */
								const double z = q->z[p] + l->d[x];
								const double v = l->h[x] * ch_sinc(0.5 * kw * l->h[x]
								                 * (l->d[x] / q->mo[co] + l->kap));
								int lo = 0, hi = t->n - 1;
								double wl;
								if (z < t->z[0] - 0.5 * t->h[0] - 1e-12 ||
								    z > t->z[hi] + 0.5 * t->h[hi] + 1e-12)
									continue;
								while (hi - lo > 1) {
									const int md = (lo + hi) / 2;
									if (t->z[md] <= z) lo = md; else hi = md;
								}
								wl = (hi == lo) ? 1.0 : (t->z[hi] - z) / (t->z[hi] - t->z[lo]);
								wl = fmin(fmax(wl, 0.0), 1.0);
								for (i = 0; i < 2; i++) {
									const int to = i ? hi : lo;
									const double ww = v * (i ? 1.0 - wl : wl);
									double b, cb, sb;
									if (ww == 0.0) continue;
									b = kw * l->kap * (t->z[to] - z);
									cb = cos(b); sb = sin(b);
									t->D[2 * ((size_t)to * t->m + x)] += ww * (vr * cb - vi * sb);
									t->D[2 * ((size_t)to * t->m + x) + 1] += ww * (vr * sb + vi * cb);
								}
							}
						}
					}
				}
				po.n = mark;
				Hr[(size_t)qb * NF + fi] = sr / (4.0 * GA_PI) * loss[qb];
				Hi[(size_t)qb * NF + fi] = si / (4.0 * GA_PI) * loss[qb];
				if (sr != 0.0 || si != 0.0) any = 1;
			}
		}
next:
		fi = fend;
	}
	if (any) {      /* スペクトルを補間して逆 FFT (最短経路の遅れの端数は位相で) */
		const int N = g->fftn;
		const double t0 = (sdelay + m0 / GA_C0) * GA_FS, n0 = floor(t0), fr = t0 - n0;
		double *re = (double *)calloc(2 * (size_t)N, sizeof(double)), *im;
		/* 直前へのにじみ (帯域制限ぶん) も含めて置く。組ごとに周波数を絞ったときは、
		 * 埋めた所のスペクトルの折れ目のぶん裾が長い (バンドの重みを掛けると消える) */
		const int pre = (ng > 1) ? 4096 : 64, len = g->nsamples;
		const int lo = ((int)n0 - pre > 0) ? (int)n0 - pre : 0;
		int q;
		if (!re) { rc = -1; goto done; }
		im = re + N;
		tk->nlo = lo; tk->nhi = len - 1;
		tk->x = (double *)malloc((size_t)(len - lo) * ng * sizeof(double));
		if (!tk->x) { free(re); rc = -1; goto done; }
		if (ng > 1) chain_fill(&tk->bd, Hr, Hi, NF, lstep);
		for (qb = 0; qb < ng; qb++) {
			const double *Gr = Hr + (size_t)qb * NF, *Gi = Hi + (size_t)qb * NF;
			memset(re, 0, 2 * (size_t)N * sizeof(double));
			for (q = 0; q < N / 2; q++) {
				const double f = (double)q * GA_FS / N, a = -2.0 * GA_PI * f * fr / GA_FS;
				double hr, hi;
				if (f <= GA_CH_FLO) {              /* 直流では実数 */
					hr = Gr[0]; hi = Gi[0] * f / GA_CH_FLO;
				}
				else if (f >= GA_CH_FHI) {         /* 有効帯域の上 : なめらかに 0 へ */
					const double v = 0.5 + 0.5 * cos(GA_PI * (f - GA_CH_FHI)
					                                 / (0.5 * GA_FS - GA_CH_FHI));
					hr = Gr[NF - 1] * v; hi = Gi[NF - 1] * v;
				}
				else {
					const double u = log(f / GA_CH_FLO) / lstep;
					int j = (int)u - 1, c, d;
					if (j < 0) j = 0;
					if (j > NF - 4) j = NF - 4;
					hr = hi = 0.0;
					for (c = 0; c < 4; c++) {
						double L = 1.0;
						for (d = 0; d < 4; d++)
							if (d != c) L *= (u - (j + d)) / (c - d);
						hr += L * Gr[j + c]; hi += L * Gi[j + c];
					}
				}
				re[q] = hr * cos(a) - hi * sin(a);
				im[q] = hr * sin(a) + hi * cos(a);
				if (q > 0) { re[N - q] = re[q]; im[N - q] = -im[q]; }
				else im[0] = 0.0;
			}
			ga_fft(g, re, im, 1);
			for (q = lo; q < len; q++) {
				int c = q - (int)n0;
				if (c < 0) c += N;
				tk->x[(size_t)(q - lo) * ng + qb] = re[c] / N;
			}
			for (q = 0; ng > 1 && q < ((int)n0 - lo) / 2; q++)   /* 始まりをなめらかに */
				tk->x[(size_t)q * ng + qb] *= 0.5 - 0.5 * cos(GA_PI * (q + 0.5) / (((int)n0 - lo) / 2));
		}
		free(re);
		if (rc == 0) rc = 1;
	}
done:
	free(po.p);
	free(Hr);
	free(nd);
	free(lk);
	return rc;
}


#define GA_DIF_BATCH 256        /* 一度に積分して保持する経路族の数 (吸音を入れるときは波形が
                                 * 最大 GA_NBAND 組なので、その分減らす — dif_batch) */

int ga_dif_threads(void)
{
#ifdef _OPENMP
	int n = omp_get_max_threads();
	return (n > 0) ? n : 1;
#else
	return 1;
#endif
}

/* 積分が同じになるバンドをまとめる : 稜線の面が全部剛なバンドは 1 組。吸音のある
 * バンドは、面に沿う減衰が周波数で変わるので 1 バンドずつ */
static void task_bands(const ga_t *g, const ga_hop_t *hop, dif_task_t *t)
{
	dif_bands_t *k = &t->bd;
	const ga_edge_t *e[GA_CH_NMAX];
	int n = 0, b, i, q;
	k->ng = 1;
	k->rb[0] = -1;
	k->mask[0] = (1u << GA_NBAND) - 1u;
	if (!g->diffraction_abs) return;
	e[n++] = t->e1;
	if (t->nch) for (i = 1; i < t->nch; i++) e[n++] = &g->edge[hop[t->hop[i - 1]].j];
	else if (t->e2) e[n++] = t->e2;
	k->ng = 0;
	for (b = 0; b < GA_NBAND; b++) {
		int rigid = 1;
		for (i = 0; i < n; i++)
			if (!face_rigid(g, e[i], 0, b) || !face_rigid(g, e[i], 1, b)) rigid = 0;
		for (q = 0; q < k->ng; q++) if (rigid && k->rb[q] < 0) break;
		if (q == k->ng) {
			k->rb[q] = rigid ? -1 : b;
			k->mask[q] = 0;
			k->ng++;
		}
		k->mask[q] |= 1u << b;
	}
}

/* 1 本積分し、作業列から結果の範囲だけを写し取って作業列を 0 に戻す */
static void task_run(const ga_t *g, const ga_hop_t *hop, double *dif, double sdelay,
                     dif_task_t *k)
{
	int hit;
	k->nlo = g->nsamples; k->nhi = -1;
	k->z1 = k->z2 = 0.0;
	k->x = NULL; k->oom = 0;
	task_bands(g, hop, k);
	if (k->nch) {
		const int rc = chain_run(g, hop, k, sdelay);
		k->oom = (rc < 0) ? -rc : 0;
		return;
	}
	if (k->gap)
		hit = dif_integrate_gap(g, dif, k->e1, k->e2, k->mid, &k->bd, &k->Sv, &k->Rv, sdelay,
		                        &k->nlo, &k->nhi, &k->z1, &k->z2, 0);
	else if (k->e2)
		hit = dif_integrate2(g, dif, k->e1, k->e2, k->mid, &k->bd, &k->Sv, &k->Rv, sdelay,
		                     &k->nlo, &k->nhi, &k->z1, &k->z2);
	else
		hit = dif_integrate(g, dif, k->e1, &k->bd, &k->Sv, &k->Rv, sdelay,
		                    &k->nlo, &k->nhi, &k->z1);
	if (k->nhi < k->nlo) return;
	{
		double *w = dif + (size_t)k->nlo * k->bd.ng;
		const size_t nb = (size_t)(k->nhi - k->nlo + 1) * k->bd.ng * sizeof(double);
		if (hit) {
			k->x = (double *)malloc(nb);
			if (k->x) memcpy(k->x, w, nb);
			else k->oom = 1;
		}
		memset(w, 0, nb);
	}
}

/* 鎖の波形を band[] へ : 係数は最短経路の通過点で評価する */
static void chain_flush(ga_t *g, int si, double *band, const ga_hop_t *hop,
                        const dif_task_t *k)
{
	const ga_edge_t *e = k->e1;
	double Z1[3], Zp[3], Z[3], fM[GA_NBAND], f[GA_NBAND], d[3], L;
	int i, b, c;
	for (b = 0; b < GA_NBAND; b++) fM[b] = 1.0;
	edge_point(e, k->zc[0], Z1);
	for (c = 0; c < 3; c++) d[c] = Z1[c] - k->Sv.p[c];
	L = sqrt(dot3(d, d));
	memcpy(Zp, Z1, sizeof(Zp));
	for (i = 1; i < k->nch; i++) {
		const ga_hop_t *h = &hop[k->hop[i - 1]];
		dif_end_t m;
		e = &g->edge[h->j];
		edge_point(e, k->zc[i], Z);
		memcpy(m.p, Zp, sizeof(m.p));
		m.ref = h->mid;
		if (h->mid >= 0) ga_surf_mirror(&g->surf[h->mid], Zp, m.p);
		for (c = 0; c < 3; c++) d[c] = Z[c] - m.p[c];
		L += sqrt(dot3(d, d));
		end_factor(g, &m, Z, f);
		for (b = 0; b < GA_NBAND; b++) fM[b] *= f[b];
		memcpy(Zp, Z, sizeof(Zp));
	}
	for (c = 0; c < 3; c++) d[c] = k->Rv.p[c] - Zp[c];
	L += sqrt(dot3(d, d));
	amp_flush(g, si, band, &k->Sv, &k->Rv, Z1, Zp, L, fM, &k->bd, k->x, k->nlo, k->nhi);
}

/* たまった仕事 task[0..n-1] を積分し、band[] へ足す。
 *
 * 積分だけを並列にする : 仕事ごとの積分は他と独立で、スレッドごとの作業列
 * (g->dif + スレッド番号 x nsamples) に書き、結果を仕事ごとに分けて保持する。
 * band[] への足し込みは 1 スレッドで仕事の番号順に行うので、浮動小数点の
 * 加算の順序はスレッド数や割り当てに依らず、結果はビット一致する
 * (リダクションを使わない — 検証 F)。 */
static int tasks_flush(ga_t *g, const ga_hop_t *hop, int ri, int si, double *band,
                       dif_task_t *task, int n)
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
		task_run(g, hop, g->dif + (size_t)th * g->nsamples * (g->diffraction_abs ? GA_NBAND : 1), sdelay, &task[i]);
	}
	for (i = 0; i < n; i++) {
		const dif_task_t *k = &task[i];
		double Z1[3], Z2[3];
		if (k->oom && !oom) oom = k->oom;
		if (!k->x) continue;
		if (!oom && k->nch) {
			chain_flush(g, si, band, hop, k);
			g->recv[ri].ndiffn++;
		}
		else if (!oom) {
			edge_point(k->e1, k->z1, Z1);
			if (k->e2) edge_point(k->e2, k->z2, Z2);
			else memcpy(Z2, Z1, sizeof(Z2));
			dif_flush(g, si, band, &k->Sv, &k->Rv, Z1, Z2, k->mid, &k->bd, k->x, k->nlo, k->nhi);
			if (k->gap) g->recv[ri].ndiff_gap++;
			else if (k->e2) g->recv[ri].ndiff2++;
			else {
				g->recv[ri].ndiff++;
				if (k->Sv.ref >= 0 || k->Rv.ref >= 0) g->recv[ri].ndiff_refl++;
			}
		}
		free(k->x);
	}
	if (oom == 1) ga_err(g, "out of memory (diffraction waveforms)");
	if (oom == 2)
		ga_err(g, "diffraction of order 3 or 4: more than %d integration steps on one "
		       "edge (a source or receiver almost touches an edge?)", GA_CH_NGRID);
	return oom != 0;
}

#define GA_CH_SEE  256          /* 端が見えるかを調べる稜線上の点の数 */
#define GA_CH_SEE2 32           /* 区間が通るかを調べる点の数 (両側それぞれ) */

static int dif_batch(const ga_t *g, int n)
{
	return g->diffraction_abs ? n / GA_NBAND : n;
}

/* 端 v が稜線 e のどこかを照らすか (楔の裏側・全部遮られる組を先に除く) */
static int end_sees(const ga_t *g, const ga_edge_t *e, const dif_end_t *v)
{
	double z, r, th, Z[3];
	const double a = fmax(0.0, v->zlo), b = fmin(e->len, v->zhi);
	int i;
	edge_local(e, v->p, &z, &r, &th);
	if (r < 1e-9 || th > e->thw + 1e-12) return 0;
	for (i = 0; i < GA_CH_SEE; i++) {
		edge_point(e, a + (b - a) * (i + 0.5) / GA_CH_SEE, Z);
		if (edge_open(g, e, Z) && end_visible(g, e, Z, v)) return 1;
	}
	return 0;
}

/* 稜線 e を照らす端だけを out に写す */
static int seen_ends(const ga_t *g, const ga_edge_t *e, const dif_end_t *all, int n,
                     dif_end_t *out)
{
	int i, m = 0;
	n = live_ends(g, e, all, n, out);
	for (i = 0; i < n; i++)
		if (end_sees(g, e, &out[i])) out[m++] = out[i];
	return m;
}

/* 区間 h がどこかで通るか */
static int hop_open(const ga_t *g, const ga_hop_t *h)
{
	const ga_edge_t *e1 = &g->edge[h->i], *e2 = &g->edge[h->j];
	ga_edge_t em = *e2;
	double Z1[3], Z2[3], Z2m[3];
	int i, j;
	if (h->mid >= 0) edge_mirror(g, e2, h->mid, &em);
	for (i = 0; i < GA_CH_SEE2; i++) {
		edge_point(e1, e1->len * (i + 0.5) / GA_CH_SEE2, Z1);
		for (j = 0; j < GA_CH_SEE2; j++) {
			const double y = e2->len * (j + 0.5) / GA_CH_SEE2;
			edge_point(e2, y, Z2);
			edge_point(&em, y, Z2m);
			if (hop_visible(g, h, Z1, Z2, Z2m)) return 1;
		}
	}
	return 0;
}

/* 3 次 (diffraction_order = 4 なら 4 次も) の鎖を全部並べて積分する。経路の数が
 * GA_CH_PATHS を超えたら、黙って省かず失敗にする */
static int chains(ga_t *g, int ri, int si, double *band, dif_task_t *task,
                  const dif_end_t *as, int nas, const dif_end_t *ar, int nar)
{
	const size_t ne = (size_t)g->nsurf + 1;
	dif_end_t *tab = (dif_end_t *)malloc(2 * ne * g->nedge * sizeof(dif_end_t));
	int *cnt = (int *)malloc(2 * (size_t)g->nedge * sizeof(int));
	ga_hop_t *hop = NULL;
	int *st = (int *)calloc((size_t)g->nedge + 1, sizeof(int)); /* 稜線 i から出る区間の先頭 */
	int nhop = 0, cap = 0, i, j, mid, n, pass, rc = 0, nt = 0;
	double total = 0.0, skip = 0.0; /* 多いと 32 bit に収まらない */
	if (!tab || !cnt || !st) {
		ga_err(g, "out of memory (diffraction chains)");
		free(tab);
		free(cnt);
		free(st);
		return 1;
	}
	for (i = 0; i < g->nedge; i++) {        /* 稜線ごとに、照らす音源側・受音点側の端 */
		cnt[2 * i] = seen_ends(g, &g->edge[i], as, nas, tab + 2 * i * ne);
		cnt[2 * i + 1] = seen_ends(g, &g->edge[i], ar, nar, tab + (2 * i + 1) * ne);
	}
	for (i = 0; i < g->nedge; i++) {
		st[i] = nhop;
		for (j = 0; j < g->nedge; j++)
			for (mid = 0; mid < 2 * (g->nsurf + 1); mid++) {
				ga_hop_t h;
				if (!hop_set(g, i, j, mid / 2 - 1, mid % 2, &h) || !hop_open(g, &h)) continue;
				if (nhop == cap) {
					ga_hop_t *q;
					cap = cap ? 2 * cap : 64;
					q = (ga_hop_t *)realloc(hop, (size_t)cap * sizeof(ga_hop_t));
					if (!q) {
						ga_err(g, "out of memory (diffraction chains)");
						free(hop);
						free(tab);
						free(cnt);
						free(st);
						return 1;
					}
					hop = q;
				}
				hop[nhop++] = h;
			}
	}
	st[g->nedge] = nhop;
	for (pass = 0; pass < 2 && !rc; pass++) {       /* 1 回目は数えるだけ */
		for (n = 3; n <= g->diffraction_order && !rc; n++) {
			int c[3], lv = 0;       /* 次の区間は、直前の区間が着いた稜線から出るものだけ */
			c[0] = -1;
			while (lv >= 0 && !rc) {        /* 区間の並びを深さ優先で */
				const dif_end_t *sv, *rv;
				int ns, nr, a, b, nm;
				if (total > GA_CH_PATHS) break;         /* 上限を超えたら数え続けない */
				if (++c[lv] >= (lv ? st[hop[c[lv - 1]].j + 1] : nhop)) { lv--; continue; }
				if (lv < n - 2) { c[lv + 1] = st[hop[c[lv]].j] - 1; lv++; continue; }
				ns = cnt[2 * hop[c[0]].i];
				nr = cnt[2 * hop[c[lv]].j + 1];
				sv = tab + 2 * hop[c[0]].i * ne;
				rv = tab + (2 * hop[c[lv]].j + 1) * ne;
				for (i = 0, nm = 0; i <= lv; i++) nm += (hop[c[i]].mid >= 0);
				for (a = 0; a < ns; a++)
					for (b = 0; b < nr && !rc; b++) {
						dif_task_t *q = &task[nt];
						if (nm + (sv[a].ref >= 0) + (rv[b].ref >= 0) > g->diffraction_refl) {
							if (pass == 0) skip += 1.0;
							continue;
						}
						if (pass == 0) { total += 1.0; continue; }
						q->e1 = &g->edge[hop[c[0]].i]; q->e2 = NULL;
						q->mid = -1; q->gap = 0; q->nch = n;
						for (i = 0; i <= lv; i++) q->hop[i] = c[i];
						q->Sv = sv[a]; q->Rv = rv[b];
						if (++nt == dif_batch(g, GA_CH_BATCH)) {
							rc = tasks_flush(g, hop, ri, si, band, task, nt);
							nt = 0;
						}
					}
			}
		}
		if (pass == 0 && total <= GA_CH_PATHS)
			ga_log(g, "point #%d: diffraction of order 3%s: %.0f edge paths to "
			       "integrate; %.0f paths with more than %d specular reflections left "
			       "out (acoustic.ga.diffraction_reflections)", ri + 1,
			       (g->diffraction_order >= 4) ? " and 4" : "", total, skip,
			       g->diffraction_refl);
		if (pass == 0 && total > GA_CH_PATHS) {
			ga_err(g, "acoustic.ga.diffraction_order = %d needs more than %d edge "
			       "paths per source and receiver; use a lower order, "
			       "a smaller diffraction_reflections or fewer obstacles", g->diffraction_order, GA_CH_PATHS);
			rc = 1;
		}
	}
	if (!rc && nt > 0) rc = tasks_flush(g, hop, ri, si, band, task, nt);
	free(hop);
	free(tab);
	free(cnt);
	free(st);
	return rc;
}

/* 音源 si -> 受音点 ri の回折 (1 次、diffraction_order に応じて 2〜4 次も。
 * 反射を含む経路も) を band[] へ置く */
int ga_diffraction(ga_t *g, int ri, int si, double *band)
{
	const double S[3] = { g->feedpos[3 * si + 0], g->feedpos[3 * si + 1],
	                      g->feedpos[3 * si + 2] };
	const double R[3] = { g->recv[ri].x, g->recv[ri].y, g->recv[ri].z };
	dif_end_t *buf, *as, *ar, *sv, *rv;
	dif_task_t *task;
	int k, k2, i, j, nas, nar, ns, nr, nt = 0, rc = 0, brk;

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
	if (g->diffraction_order >= 3)  /* 経路の数の上限を先に判定する (2 次の計算は長い) */
		rc = chains(g, ri, si, band, task, as, nas, ar, nar);
	for (k = 0; k < g->nedge && !rc; k++) {
		const ga_edge_t *e = &g->edge[k];
		ns = live_ends(g, e, as, nas, sv);
		nr = live_ends(g, e, ar, nar, rv);
		for (i = 0; i < ns; i++)
			for (j = 0; j < nr && !rc; j++) {
				dif_task_t *q = &task[nt];
				if (fmin(sv[i].zhi, rv[j].zhi) <= fmax(sv[i].zlo, rv[j].zlo)) continue;
				q->nch = 0;
				q->e1 = e; q->e2 = NULL; q->mid = -1; q->gap = 0;
				q->Sv = sv[i]; q->Rv = rv[j];
				if (++nt == dif_batch(g, GA_DIF_BATCH)) {
					rc = tasks_flush(g, NULL, ri, si, band, task, nt);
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
			if (e1->geom != e2->geom) continue;
			nr = live_ends(g, e2, ar, nar, rv);
			for (mid = -1; mid < g->nsurf; mid++) {
				/* k == k2 は面を下りて床で反射し、同じ稜線へ戻る経路 (mid >= 0) */
				if (mid < 0 && k == k2) continue;
				if (e1->geom < 0 ? !room_joined(g, e1, e2, mid, &brk)
				                 : (mid >= 0 && !mid_live(g, e1->geom, mid))) continue;
				for (i = 0; i < ns; i++)
					for (j = 0; j < nr && !rc; j++) {
						dif_task_t *q = &task[nt];
						q->nch = 0;
						q->e1 = e1; q->e2 = e2; q->mid = mid; q->gap = 0;
						q->Sv = sv[i]; q->Rv = rv[j];
						if (++nt == dif_batch(g, GA_DIF_BATCH)) {
							rc = tasks_flush(g, NULL, ri, si, band, task, nt);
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
						q->nch = 0;
						q->e1 = e1; q->e2 = e2; q->mid = mid; q->gap = 1;
						q->Sv = sv[i]; q->Rv = rv[j];
						if (++nt == dif_batch(g, GA_DIF_BATCH)) {
							rc = tasks_flush(g, NULL, ri, si, band, task, nt);
							nt = 0;
						}
					}
			}
		}
	}
	if (!rc && nt > 0) rc = tasks_flush(g, NULL, ri, si, band, task, nt);
	free(buf);
	free(task);
	return rc;
}
