/* ga_mesh.c — 三角形メッシュの室 (.ofdx acoustic.room.mesh — OpenFDTD-X の ADR-0019)
 *
 * 室の境界を、閉じた三角形メッシュで与える。2 方向に傾いた面・曲がった壁・CAD で
 * 作った室のためのもので、キーが無ければ何もしない (従来の直方体の室)。ここでは
 *   - 点検 : 閉じているか、向きがそろっているか、面どうしが突き抜けていないか。
 *     直せない形は、理由と場所を出して失敗させる (形を勝手に変えない)
 *   - 法線を室の側へそろえる。容積 (発散定理)・表面積は厳密
 *   - 同じ平面でつながる三角形を 1 枚の反射面にまとめる (鏡像法の面の数を減らす)
 *   - smooth の部位 (曲面を平らな面で近似したもの) の、頂点の法線
 *   - 交差判定の木 (外接箱の二分木)。答えは「最も近い三角形、同じ距離なら番号の
 *     小さい方」で決まるので、木の形には依らない
 * を行う。FDTD 側 (mesh.c) と同じキー・同じ点検だが、別バイナリなので実装は
 * 共有しない。
 *
 * smooth を分ける理由 : 平らな面に細かく割った曲面を鏡像法に入れると、隣り合う面の
 * 像がほぼ同時に届いて振幅で足し合わさり、反射が 6〜11 dB 強すぎる (面を細かくしても
 * 直らない)。smooth の部位は像を作らず、レイだけが反射を運ぶ。レイは三角形の中で
 * 補間した法線で反射するので、面の折れ目が残らない。
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ga.h"

#define GA_MESH_LEAF    4       /* 木の葉に入れる三角形の数 */
#define GA_MESH_STACK   64      /* 木をたどる積み上げ (深さは log2(三角形) 程度) */
#define GA_MESH_PAD     1e-7    /* 木の箱の余裕 [m] */
#define GA_MESH_BACK    1e-8    /* 出発点が面の裏側にあってもよい距離 (丸め) [m] */
#define GA_MESH_PLANE   1e-5    /* 同じ平面とみなす頂点のずれ (単精度の STL の丸めを許す) [m] */
#define GA_MESH_THIN    1e-3    /* 高さがこれより細い三角形は法線を信用しない (丸めで決まる) [m] */
#define GA_MESH_SIDE    2e-6    /* 面の表と裏を調べる点を面から離す距離 [m] */
#define GA_MESH_AMIN    1e-12   /* これより小さい三角形は音の計算に使わない [m^2] */
#define GA_MESH_COARSE  10.0    /* smooth の隣り合う面の角度がこれを超えたら警告 [度] */
#define GA_MESH_COARSE_TOL 0.05 /* その余裕 : ちょうど 10 度の面が丸めで超える分 [度] */
#define GA_MESH_CREASE  30.0    /* これを超える折れ目は smooth でも角のまま [度] */
#define GA_MESH_FACET   15.0    /* smooth でない部位が曲面らしいかを見る角度 [度] */

static double mdot(const double a[3], const double b[3])
{
	return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void mcross(const double a[3], const double b[3], double c[3])
{
	c[0] = a[1] * b[2] - a[2] * b[1];
	c[1] = a[2] * b[0] - a[0] * b[2];
	c[2] = a[0] * b[1] - a[1] * b[0];
}

static const double *vert(const ga_mesh_t *m, int t, int k)
{
	return m->v + 3 * (size_t)m->t[3 * (size_t)t + k];
}

/* ── 三角形と直線 p + t d の交差 ──────────────────────────────────
 * 戻り値 : 1 = 室の側から外へ抜ける、-1 = 外から室へ入る、0 = 当たらない。
 * *u, *v は頂点 1, 2 の重み。tol は辺の外側へ許す幅 (重みの単位)。三角形の
 * 頂点は、室の側から見て反時計回りにそろえてある (prepare の後) */
static int tri_cross(const ga_mesh_t *m, int q, const double p[3], const double d[3],
                     double tol, double *t, double *u, double *v, double *det)
{
	const double *a = vert(m, q, 0), *b = vert(m, q, 1), *c = vert(m, q, 2);
	double e1[3], e2[3], h[3], s[3], r[3], f;
	int k;
	for (k = 0; k < 3; k++) {
		e1[k] = b[k] - a[k];
		e2[k] = c[k] - a[k];
		s[k] = p[k] - a[k];
	}
	mcross(d, e2, h);
	*det = mdot(e1, h);
	if (*det == 0.0) return 0;
	f = 1.0 / *det;
	*u = f * mdot(s, h);
	if (*u < -tol || *u > 1.0 + tol) return 0;
	mcross(s, e1, r);
	*v = f * mdot(d, r);
	if (*v < -tol || *u + *v > 1.0 + tol) return 0;
	*t = f * mdot(e2, r);
	return (*det > 0.0) ? 1 : -1;
}

/* ── 木 : 外接箱の二分木 ────────────────────────────────────────── */

/* 中央値で二分する (選択の順序は (値, 番号) — 同じ値があっても結果は一意)。
 * ord[s .. s+c-1] のうち小さい方 k 個を前に集める */
static void split_at(int *ord, const double *cen, int ax, int s, int c, int k)
{
	int lo = s, hi = s + c - 1;
	k += s;
	while (lo < hi) {
		const int pv = ord[lo + (hi - lo) / 2];
		const double pk = cen[3 * (size_t)pv + ax];
		int i = lo, j = hi;
		while (i <= j) {
			while (cen[3 * (size_t)ord[i] + ax] < pk ||
			       (cen[3 * (size_t)ord[i] + ax] == pk && ord[i] < pv)) i++;
			while (cen[3 * (size_t)ord[j] + ax] > pk ||
			       (cen[3 * (size_t)ord[j] + ax] == pk && ord[j] > pv)) j--;
			if (i <= j) {
				int x = ord[i];
				ord[i] = ord[j];
				ord[j] = x;
				i++; j--;
			}
		}
		if (k <= j) hi = j;
		else if (k >= i) lo = i;
		else return;
	}
}

/* 節を行きがけ順に並べる : 左の子は次の節、右の子は right。戻り値は節の番号。
 * ord[s .. s+c-1] の三角形を並べ替えて node に木を作る (*nn = 節の数) */
static int tree_build(const ga_mesh_t *m, int *ord, ga_mnode_t *node, int *nn,
                      const double *cen, int s, int c)
{
	const int id = (*nn)++;
	ga_mnode_t *n = &node[id];
	double clo[3], chi[3];
	int i, j, k, ax = 0;
	for (k = 0; k < 3; k++) {
		n->lo[k] = clo[k] = 1e300;
		n->hi[k] = chi[k] = -1e300;
	}
	for (i = s; i < s + c; i++) {
		const int t = ord[i];
		for (k = 0; k < 3; k++) {
			for (j = 0; j < 3; j++) {
				const double x = vert(m, t, j)[k];
				if (x < n->lo[k]) n->lo[k] = x;
				if (x > n->hi[k]) n->hi[k] = x;
			}
			if (cen[3 * (size_t)t + k] < clo[k]) clo[k] = cen[3 * (size_t)t + k];
			if (cen[3 * (size_t)t + k] > chi[k]) chi[k] = cen[3 * (size_t)t + k];
		}
	}
	for (k = 0; k < 3; k++) {
		n->lo[k] -= GA_MESH_PAD;
		n->hi[k] += GA_MESH_PAD;
		if (chi[k] - clo[k] > chi[ax] - clo[ax]) ax = k;
	}
	n->start = s;
	n->count = c;
	n->right = -1;
	n->axis = ax;
	if (c > GA_MESH_LEAF) {
		int r;
		split_at(ord, cen, ax, s, c, c / 2);
		tree_build(m, ord, node, nn, cen, s, c / 2);
		r = tree_build(m, ord, node, nn, cen, s + c / 2, c - c / 2);
		node[id].right = r;
		node[id].count = 0;
	}
	return id;
}

/* 直線 p + t d (t0 <= t <= t1) が節の箱に掛かるか。軸ごとの分岐を置かない書き方
 * (レイ追跡の時間の大半がここ) */
#define MLO(a, b) (((a) < (b)) ? (a) : (b))
#define MHI(a, b) (((a) > (b)) ? (a) : (b))
static int box_hit(const ga_mnode_t *n, const double p[3], const double inv[3],
                   double t0, double t1)
{
	const double a0 = (n->lo[0] - p[0]) * inv[0], b0 = (n->hi[0] - p[0]) * inv[0];
	const double a1 = (n->lo[1] - p[1]) * inv[1], b1 = (n->hi[1] - p[1]) * inv[1];
	const double a2 = (n->lo[2] - p[2]) * inv[2], b2 = (n->hi[2] - p[2]) * inv[2];
	const double l0 = MLO(a0, b0), l1 = MLO(a1, b1), l2 = MLO(a2, b2);
	const double h0 = MHI(a0, b0), h1 = MHI(a1, b1), h2 = MHI(a2, b2);
	t0 = MHI(t0, l0); t0 = MHI(t0, l1); t0 = MHI(t0, l2);
	t1 = MLO(t1, h0); t1 = MLO(t1, h1); t1 = MLO(t1, h2);
	return t0 <= t1;
}

static void inv_dir(const double d[3], double inv[3])
{
	int k;
	for (k = 0; k < 3; k++)
		inv[k] = 1.0 / ((fabs(d[k]) < 1e-200) ? ((d[k] < 0.0) ? -1e-200 : 1e-200) : d[k]);
}

/* 室の中の点 p から向き d へ進んで最初に当たる三角形 (無ければ -1)。*t に距離、
 * fn に面の法線、hn に反射に使う法線 (smooth は補間) を返す。室の側から壁へ
 * 向かう面だけを見るので、いま反射した面に当たり直すことはない */
int ga_mesh_hit(const ga_mesh_t *m, const double p[3], const double d[3],
                double *t, double fn[3], double hn[3])
{
	double best = 1e300, bu = 0.0, bv = 0.0, inv[3];
	int st[GA_MESH_STACK], sp = 0, bi = -1, i, k;
	inv_dir(d, inv);
	st[sp++] = 0;
	while (sp > 0) {
		const int id = st[--sp];
		const ga_mnode_t *n = &m->node[id];
		if (!box_hit(n, p, inv, -1e-3, best)) continue;
		if (n->right >= 0) {                   /* 手前の子を先に見る (早く絞れる) */
			const int up = (d[n->axis] > 0.0);
			st[sp++] = up ? n->right : id + 1;
			st[sp++] = up ? id + 1 : n->right;
			continue;
		}
		for (i = n->start; i < n->start + n->count; i++) {
			const int q = m->ord[i];
			double x, u, v, det;
			if (mdot(d, m->n + 3 * (size_t)q) > 1e-9) continue;      /* 裏向き */
			if (tri_cross(m, q, p, d, 1e-10, &x, &u, &v, &det) <= 0) continue;
			/* x < 0 : 面の裏側。丸めの範囲 (面からの距離 = x det / (2 面積)) なら
			 * いま面の上にいるとみなす */
			if (x < 0.0) {
				if (x * det < -GA_MESH_BACK * 2.0 * m->area[q]) continue;
				x = 0.0;
			}
			if (x < best || (x == best && q < bi)) { best = x; bi = q; bu = u; bv = v; }
		}
	}
	if (bi < 0) return -1;
	*t = best;
	memcpy(fn, m->n + 3 * (size_t)bi, 3 * sizeof(double));
	memcpy(hn, fn, 3 * sizeof(double));
	if (m->vn && m->pt[m->part[bi]].smooth) {
		const double *w = m->vn + 9 * (size_t)bi;
		double l;
		for (k = 0; k < 3; k++)
			hn[k] = (1.0 - bu - bv) * w[k] + bu * w[3 + k] + bv * w[6 + k];
		l = sqrt(mdot(hn, hn));
		if (l > 0.0) for (k = 0; k < 3; k++) hn[k] /= l;
		else memcpy(hn, fn, 3 * sizeof(double));
	}
	return bi;
}

/* 線分 a -> b が途中で室の外へ出るか。端が面の上にある (反射点・稜線の点) とき、
 * その面は数えない : 両端とも面から 2 GA_MESH_PLANE より離れている面だけを見る
 * (反射点は組の平面の上にあり、三角形そのものとは GA_MESH_PLANE までずれうる)。
 * 室の外側を囲むだけの面は遮りえないので、内側へ張り出した面だけの木 (bnode) を
 * たどる (make_blockers)。回折の計算時間の大半がここ */
int ga_mesh_blocks(const ga_mesh_t *m, const double a[3], const double b[3])
{
	const double eps = 2.0 * GA_MESH_PLANE;
	double d[3], inv[3];
	int st[GA_MESH_STACK], sp = 0, i, k;
	if (m->nblock == 0) return 0;
	for (k = 0; k < 3; k++) d[k] = b[k] - a[k];
	inv_dir(d, inv);
	st[sp++] = 0;
	while (sp > 0) {
		const int id = st[--sp];
		const ga_mnode_t *n = &m->bnode[id];
		if (!box_hit(n, a, inv, 0.0, 1.0)) continue;
		if (n->right >= 0) {
			st[sp++] = n->right;
			st[sp++] = id + 1;
			continue;
		}
		for (i = n->start; i < n->start + n->count; i++) {
			const int q = m->bord[i];
			const double *nq = m->n + 3 * (size_t)q, *w = vert(m, q, 0);
			double x, u, v, det;
			/* 面からの距離だけで、多くの三角形が落ちる */
			if (nq[0] * (a[0] - w[0]) + nq[1] * (a[1] - w[1]) + nq[2] * (a[2] - w[2]) <= eps ||
			    nq[0] * (b[0] - w[0]) + nq[1] * (b[1] - w[1]) + nq[2] * (b[2] - w[2]) >= -eps)
				continue;
			if (tri_cross(m, q, a, d, 0.0, &x, &u, &v, &det) > 0) return 1;
		}
	}
	return 0;
}

/* 三角形 t の高さ (最も長い辺に対する) が GA_MESH_THIN より細いか */
static int thin(const ga_mesh_t *m, int t)
{
	double l2 = 0.0;
	int j, k;
	for (j = 0; j < 3; j++) {
		const double *a = vert(m, t, j), *b = vert(m, t, (j + 1) % 3);
		double s = 0.0;
		for (k = 0; k < 3; k++) s += (b[k] - a[k]) * (b[k] - a[k]);
		if (s > l2) l2 = s;
	}
	return m->area[t] < GA_MESH_AMIN || 2.0 * m->area[t] < GA_MESH_THIN * sqrt(l2);
}

/* 三角形 t の平面より外に、室の頂点があるか (GA_MESH_PLANE までのずれは許す)。無ければ
 * 室全体がこの面の内側にあるので、室の中の 2 点を結ぶ線分がこの面から出ることはない
 * (反射点のずれを足しても、ga_mesh_blocks が許す 2 GA_MESH_PLANE に収まる) */
static int juts_in(const ga_mesh_t *m, int t)
{
	const double *n = m->n + 3 * (size_t)t, *w = vert(m, t, 0);
	int st[GA_MESH_STACK], sp = 0, i, k;
	st[sp++] = 0;
	while (sp > 0) {
		const int id = st[--sp];
		const ga_mnode_t *q = &m->node[id];
		double h = 0.0;                        /* 節の箱の、面から最も外の隅 */
		for (k = 0; k < 3; k++) h += n[k] * (((n[k] > 0.0) ? q->lo[k] : q->hi[k]) - w[k]);
		if (h >= -GA_MESH_PLANE) continue;
		if (q->right >= 0) {
			st[sp++] = q->right;
			st[sp++] = id + 1;
			continue;
		}
		for (i = 3 * q->start; i < 3 * (q->start + q->count); i++) {
			const double *v = vert(m, m->ord[i / 3], i % 3);
			if (n[0] * (v[0] - w[0]) + n[1] * (v[1] - w[1]) + n[2] * (v[2] - w[2])
			    < -GA_MESH_PLANE) return 1;
		}
	}
	return 0;
}

/* 室の中の線分を遮りうる三角形 (juts_in) だけを集めて、ga_mesh_blocks の木を作る。
 * 細い三角形は法線を信用できないので、遮りうる側に入れておく。ただし、ほかの面が
 * すべて外側なら室は凸で、遮る面は無い (nblock = 0) */
static int make_blockers(ga_t *g, const double *cen)
{
	ga_mesh_t *m = g->mesh;
	const int na = m->nord;
	int i, nn = 0, nin = 0;
	m->nblock = 0;
	m->bord = (int *)malloc((size_t)na * sizeof(int));
	if (!m->bord) goto oom;
	for (i = 0; i < na; i++) {
		const int t = m->ord[i], th = thin(m, t);
		if (!th && !juts_in(m, t)) continue;
		if (!th) nin++;
		m->bord[m->nblock++] = t;
	}
	if (nin == 0) m->nblock = 0;
	if (m->nblock == 0) return 0;
	m->bnode = (ga_mnode_t *)malloc(2 * (size_t)m->nblock * sizeof(ga_mnode_t));
	if (!m->bnode) goto oom;
	tree_build(m, m->bord, m->bnode, &nn, cen, 0, m->nblock);
	return 0;
oom:
	ga_err(g, "out of memory (room mesh, %d triangles)", m->nt);
	return 1;
}

/* 点 p から向き d の半直線が面を抜ける回数。*w には「外へ抜ける - 室へ入る」を返す
 * (向きのそろった閉じた面なら、室の中で 1、外で 0) */
static int crossings(const ga_mesh_t *m, const double p[3], const double d[3], int *w)
{
	double inv[3];
	int st[GA_MESH_STACK], sp = 0, i, n0 = 0;
	*w = 0;
	inv_dir(d, inv);
	st[sp++] = 0;
	while (sp > 0) {
		const int id = st[--sp];
		const ga_mnode_t *n = &m->node[id];
		if (!box_hit(n, p, inv, 0.0, 1e300)) continue;
		if (n->right >= 0) {
			st[sp++] = n->right;
			st[sp++] = id + 1;
			continue;
		}
		for (i = n->start; i < n->start + n->count; i++) {
			double x, u, v, det;
			const int s = tri_cross(m, m->ord[i], p, d, 0.0, &x, &u, &v, &det);
			if (s != 0 && x > 0.0) { n0++; *w += s; }
		}
	}
	return n0;
}

/* 半直線の向き。辺や頂点をちょうど通らないよう、軸にも対角線にも沿わない */
static const double mdirs[3][3] = {
	{  0.5377, 0.4821, 0.6917 }, { -0.6123, 0.3571, 0.7054 }, { 0.2911, -0.8132, 0.5041 }
};

/* 点 p での巻き数 (室の中 = 1、外 = 0)。3 方向の多数決 (丸めで辺の判定を誤っても
 * 答えが変わらない) */
static int winding(const ga_mesh_t *m, const double p[3])
{
	int w0, w1, w2;
	crossings(m, p, mdirs[0], &w0);
	crossings(m, p, mdirs[1], &w1);
	if (w0 == w1) return w0;
	crossings(m, p, mdirs[2], &w2);
	return (w2 == w1) ? w1 : w0;
}

int ga_mesh_inside(const ga_mesh_t *m, const double p[3])
{
	int k;
	for (k = 0; k < 3; k++) if (p[k] < m->lo[k] || p[k] > m->hi[k]) return 0;
	return winding(m, p) == 1;
}

/* 点 X (三角形 t の平面の上) が三角形の内側 (辺を含む) か */
static int tri_contains(const ga_mesh_t *m, int t, const double X[3])
{
	const double *n = m->n + 3 * (size_t)t;
	int j, k;
	for (j = 0; j < 3; j++) {
		const double *a = vert(m, t, j), *b = vert(m, t, (j + 1) % 3);
		double e[3], r[3], c[3];
		for (k = 0; k < 3; k++) { e[k] = b[k] - a[k]; r[k] = X[k] - a[k]; }
		mcross(e, r, c);
		if (mdot(c, n) < -1e-11 * sqrt(mdot(e, e))) return 0;     /* 辺から 10 pm */
	}
	return 1;
}

/* 平面の上の点 X が、反射面の組 grp の中にあるか */
int ga_mesh_contains(const ga_mesh_t *m, int grp, const double X[3])
{
	const double *bb = m->gbox + 6 * (size_t)grp;
	int i, k, st[GA_MESH_STACK], sp = 0;
	for (k = 0; k < 3; k++) if (X[k] < bb[k] || X[k] > bb[3 + k]) return 0;
	if (m->gstart[grp + 1] - m->gstart[grp] <= 16) {
		for (i = m->gstart[grp]; i < m->gstart[grp + 1]; i++)
			if (tri_contains(m, m->gtri[i], X)) return 1;
		return 0;
	}
	st[sp++] = 0;                              /* 三角形が多い組は木で絞る */
	while (sp > 0) {
		const int id = st[--sp];
		const ga_mnode_t *n = &m->node[id];
		for (k = 0; k < 3; k++)
			if (X[k] < n->lo[k] - GA_MESH_PLANE || X[k] > n->hi[k] + GA_MESH_PLANE) break;
		if (k < 3) continue;
		if (n->right >= 0) {
			st[sp++] = n->right;
			st[sp++] = id + 1;
			continue;
		}
		for (i = n->start; i < n->start + n->count; i++)
			if (m->grp[m->ord[i]] == grp && tri_contains(m, m->ord[i], X)) return 1;
	}
	return 0;
}

/* 点から線分までの距離の 2 乗 */
static double seg_dist2(const double p[3], const double a[3], const double b[3])
{
	double e[3], r[3], q[3], l2, t;
	int k;
	for (k = 0; k < 3; k++) { e[k] = b[k] - a[k]; r[k] = p[k] - a[k]; }
	l2 = mdot(e, e);
	t = (l2 > 0.0) ? mdot(r, e) / l2 : 0.0;
	if (t < 0.0) t = 0.0;
	if (t > 1.0) t = 1.0;
	for (k = 0; k < 3; k++) q[k] = r[k] - t * e[k];
	return mdot(q, q);
}

/* 点から三角形 t までの距離の 2 乗 */
static double tri_dist2(const ga_mesh_t *m, int t, const double p[3])
{
	const double *a = vert(m, t, 0), *n = m->n + 3 * (size_t)t;
	double r[3], X[3], h, d2;
	int k;
	if (m->area[t] >= GA_MESH_AMIN) {
		for (k = 0; k < 3; k++) r[k] = p[k] - a[k];
		h = mdot(r, n);
		for (k = 0; k < 3; k++) X[k] = p[k] - h * n[k];
		if (tri_contains(m, t, X)) return h * h;
	}
	d2 = seg_dist2(p, a, vert(m, t, 1));
	d2 = fmin(d2, seg_dist2(p, vert(m, t, 1), vert(m, t, 2)));
	return fmin(d2, seg_dist2(p, vert(m, t, 2), a));
}

/* 点から最も近い面までの距離 */
double ga_mesh_distance(const ga_mesh_t *m, const double p[3])
{
	double best = 1e300;
	int t;
	for (t = 0; t < m->nt; t++) {
		const double d2 = tri_dist2(m, t, p);
		if (d2 < best) best = d2;
	}
	return sqrt(best);
}

/* ── 稜線を室の中の区間に切る (回折用) ──────────────────────────── */

typedef struct { double t; } mcut_t;

static int cut_cmp(const void *x, const void *y)
{
	const double a = ((const mcut_t *)x)->t, b = ((const mcut_t *)y)->t;
	return (a > b) - (a < b);
}

/* 線分 p0 -> p1 のうち、室の中にあって壁の上に載っていない区間を out[2*i], out[2*i+1]
 * (0..1) に返す。戻り値は区間の数 (多すぎる・メモリ不足は -1)。1 つも無ければ *nwall に
 * 1 を足す (壁の上か外にある稜線の数) */
int ga_mesh_clip(const ga_mesh_t *m, const double p0[3], const double p1[3], double eps,
                 double *out, int cap, int *nwall)
{
	double d[3], len;
	mcut_t *cut = NULL;
	int n = 0, nc = 0, i, k, t, no = 0, open = 0;
	for (k = 0; k < 3; k++) d[k] = p1[k] - p0[k];
	len = sqrt(mdot(d, d));
	if (!(len > eps)) return 0;
	for (t = 0; t < m->nt; t++) {          /* 区切りの候補 : 面との交点と、面に載る区間の端 */
		const double *a = vert(m, t, 0), *nn = m->n + 3 * (size_t)t;
		double h0, h1, r[3], c[8];
		int c0 = 0;
		if (m->area[t] < GA_MESH_AMIN) continue;
		for (k = 0; k < 3; k++) r[k] = p0[k] - a[k];
		h0 = mdot(r, nn);
		for (k = 0; k < 3; k++) r[k] = p1[k] - a[k];
		h1 = mdot(r, nn);
		if (fabs(h0) < eps && fabs(h1) < eps) {     /* 面に載る : 三角形の辺との交点 */
			double lo = 0.0, hi = 1.0;
			int j;
			for (j = 0; j < 3 && lo < hi; j++) {
				const double *va = vert(m, t, j), *vb = vert(m, t, (j + 1) % 3);
				double e[3], in[3], f0, f1;
				for (k = 0; k < 3; k++) e[k] = vb[k] - va[k];
				mcross(nn, e, in);                  /* 面内で内側を向く */
				for (k = 0; k < 3; k++) r[k] = p0[k] - va[k];
				f0 = mdot(r, in);
				f1 = f0 + mdot(d, in);
				if (f0 < 0.0 && f1 < 0.0) { hi = -1.0; break; }
				if (f0 < 0.0) lo = fmax(lo, f0 / (f0 - f1));
				else if (f1 < 0.0) hi = fmin(hi, f0 / (f0 - f1));
			}
			if (lo < hi) { c[c0++] = lo; c[c0++] = hi; }
		}
		else if ((h0 < 0.0) != (h1 < 0.0)) {
			double x, u, v, det;
			if (tri_cross(m, t, p0, d, 1e-9, &x, &u, &v, &det) != 0 && x > 0.0 && x < 1.0)
				c[c0++] = x;
		}
		if (n + c0 + 2 > nc) {
			mcut_t *q;
			nc = nc ? 2 * nc : 64;
			q = (mcut_t *)realloc(cut, (size_t)nc * sizeof(mcut_t));
			if (!q) { free(cut); return -1; }
			cut = q;
		}
		for (i = 0; i < c0; i++) cut[n++].t = c[i];
	}
	if (!cut) {
		cut = (mcut_t *)malloc(2 * sizeof(mcut_t));
		if (!cut) return -1;
	}
	cut[n++].t = 0.0;
	cut[n++].t = 1.0;
	qsort(cut, (size_t)n, sizeof(mcut_t), cut_cmp);
	for (i = 0; i + 1 < n; i++) {
		const double a = cut[i].t, b = cut[i + 1].t;
		double q[3];
		int live;
		if ((b - a) * len < eps) continue;
		for (k = 0; k < 3; k++) q[k] = p0[k] + 0.5 * (a + b) * d[k];
		live = ga_mesh_inside(m, q);
		for (t = 0; t < m->nt && live; t++)
			if (tri_dist2(m, t, q) < eps * eps) live = 0;
		if (!live) { open = 0; continue; }
		if (open) { out[2 * no - 1] = b; continue; }      /* 前の区間の続き */
		if (no >= cap) { free(cut); return -1; }
		out[2 * no] = a;
		out[2 * no + 1] = b;
		no++;
		open = 1;
	}
	free(cut);
	if (no == 0) (*nwall)++;
	return no;
}

/* ── 点検と前処理 ───────────────────────────────────────────────── */

/* 辺 (頂点 a < b)。dir は三角形 t の中での向き (+1 : a -> b) */
typedef struct { int a, b, t, k, dir; } medge_t;

static int edge_cmp(const void *x, const void *y)
{
	const medge_t *p = (const medge_t *)x, *q = (const medge_t *)y;
	if (p->a != q->a) return (p->a < q->a) ? -1 : 1;
	if (p->b != q->b) return (p->b < q->b) ? -1 : 1;
	if (p->t != q->t) return (p->t < q->t) ? -1 : 1;
	return (p->k > q->k) - (p->k < q->k);
}

/* 三角形を部位ごとに、面積の大きい順に並べる */
typedef struct { int part, t; double area; } mord_t;

static int ord_cmp(const void *x, const void *y)
{
	const mord_t *p = (const mord_t *)x, *q = (const mord_t *)y;
	if (p->part != q->part) return (p->part < q->part) ? -1 : 1;
	if (p->area != q->area) return (p->area > q->area) ? -1 : 1;
	return (p->t > q->t) - (p->t < q->t);
}

static int uf_find(int *u, int a)
{
	while (u[a] != a) { u[a] = u[u[a]]; a = u[a]; }
	return a;
}

static void uf_join(int *u, int a, int b)
{
	a = uf_find(u, a);
	b = uf_find(u, b);
	if (a < b) u[b] = a;
	else if (b < a) u[a] = b;
}

/* 三角形の法線 (頂点の回りの向き) と面積 */
static void tri_normal(ga_mesh_t *m, int t)
{
	const double *a = vert(m, t, 0), *b = vert(m, t, 1), *c = vert(m, t, 2);
	double *n = m->n + 3 * (size_t)t, u[3], w[3], l;
	int k;
	for (k = 0; k < 3; k++) { u[k] = b[k] - a[k]; w[k] = c[k] - a[k]; }
	mcross(u, w, n);
	l = sqrt(mdot(n, n));
	m->area[t] = 0.5 * l;
	for (k = 0; k < 3; k++) n[k] = (0.5 * l >= GA_MESH_AMIN) ? n[k] / l : 0.0;
}

/* 三角形 t の中の点 (重心を避けて、対称な分割でも辺に当たらないようにずらす) から、
 * 法線の向きへ s だけ離れた点 */
static void side_point(const ga_mesh_t *m, int t, double s, double q[3])
{
	int k;
	for (k = 0; k < 3; k++)
		q[k] = 0.41 * vert(m, t, 0)[k] + 0.33 * vert(m, t, 1)[k] + 0.26 * vert(m, t, 2)[k]
		     + s * m->n[3 * (size_t)t + k];
}

/* 番号・座標・三角形の数の点検 */
static int check_input(ga_t *g)
{
	const ga_mesh_t *m = g->mesh;
	int i;
	if (g->nfill > 0) {
		ga_err(g, ".ofdx acoustic.room has both \"fill\" and \"mesh\" — use only one "
		       "of them to describe the room");
		return 1;
	}
	if (m->nv < 4 || m->nt < 4) {
		ga_err(g, ".ofdx acoustic.room.mesh: %d vertices and %d triangles cannot "
		       "enclose a room", m->nv, m->nt);
		return 1;
	}
	for (i = 0; i < 3 * m->nv; i++)
		if (!(fabs(m->v[i]) < 1e6)) {
			ga_err(g, ".ofdx acoustic.room.mesh: vertex %d has a bad coordinate (%g)",
			       i / 3, m->v[i]);
			return 1;
		}
	for (i = 0; i < 3 * m->nt; i++)
		if (m->t[i] < 0 || m->t[i] >= m->nv) {
			ga_err(g, ".ofdx acoustic.room.mesh: triangle %d of parts[%d] refers to "
			       "vertex %d, but there are %d vertices (numbers start at 0)",
			       i / 3 - m->pt[m->part[i / 3]].t0, m->part[i / 3], m->t[i], m->nv);
			return 1;
		}
	return 0;
}

/* 辺の点検と、隣の三角形 nb[3*t + k] (無ければ -1)、つながった面の組 uf */
static int check_edges(ga_t *g, int *nb, int *uf)
{
	const ga_mesh_t *m = g->mesh;
	const int ne = 3 * m->nt;
	medge_t *e = (medge_t *)malloc((size_t)ne * sizeof(medge_t));
	int i, j, nopen = 0, nflip = 0, io = 0, jf = 0;
	if (!e) {
		ga_err(g, "out of memory (room mesh, %d edges)", ne);
		return 1;
	}
	for (i = 0; i < ne; i++) {
		const int t = i / 3, k = i % 3, a = m->t[i], b = m->t[3 * t + (k + 1) % 3];
		e[i].a = (a < b) ? a : b;
		e[i].b = (a < b) ? b : a;
		e[i].t = t;
		e[i].k = k;
		e[i].dir = (a < b) ? 1 : -1;
		nb[i] = -1;
	}
	for (i = 0; i < m->nt; i++) uf[i] = i;
	qsort(e, (size_t)ne, sizeof(medge_t), edge_cmp);
	for (i = 0; i < ne; i = j) {
		int sum = 0;
		for (j = i; j < ne && e[j].a == e[i].a && e[j].b == e[i].b; j++) {
			sum += e[j].dir;
			uf_join(uf, e[i].t, e[j].t);
		}
		if (e[i].a == e[i].b) continue;        /* 同じ頂点を 2 回使う三角形 */
		if ((j - i) % 2) { if (nopen++ == 0) io = i; }
		else if (sum != 0) { if (nflip++ == 0) jf = i; }
		else if (j - i == 2) {
			nb[3 * e[i].t + e[i].k] = e[i + 1].t;
			nb[3 * e[i + 1].t + e[i + 1].k] = e[i].t;
		}
	}
	if (nopen || nflip) {
		const medge_t *q = &e[nopen ? io : jf];
		const double *a = m->v + 3 * (size_t)q->a, *b = m->v + 3 * (size_t)q->b;
		if (nopen)
			ga_err(g, ".ofdx acoustic.room.mesh is not closed: %d edge(s) are used by an "
			       "odd number of triangles, first at (%.4g, %.4g, %.4g) - (%.4g, %.4g, "
			       "%.4g) m, triangle %d of parts[%d]. Fill the hole, and let "
			       "neighbouring triangles share vertex numbers", nopen, a[0], a[1], a[2],
			       b[0], b[1], b[2], q->t - m->pt[m->part[q->t]].t0, m->part[q->t]);
		else
			ga_err(g, ".ofdx acoustic.room.mesh: the triangles are not oriented "
			       "consistently at %d edge(s), first at (%.4g, %.4g, %.4g) - (%.4g, "
			       "%.4g, %.4g) m, triangle %d of parts[%d]. List the vertices of all "
			       "triangles in the same turning direction (seen from inside the room)",
			       nflip, a[0], a[1], a[2], b[0], b[1], b[2],
			       q->t - m->pt[m->part[q->t]].t0, m->part[q->t]);
		free(e);
		return 1;
	}
	free(e);
	return 0;
}

/* つながった面の組ごとに、法線を室の側へ向ける。室の中 = 半直線が面を奇数回
 * 抜ける所 (柱のような内側の殻の中は外になる) */
static int orient(ga_t *g, int *uf, int *nb, const mord_t *so, int *ncomp, int *nspace)
{
	ga_mesh_t *m = g->mesh;
	signed char *st = (signed char *)calloc((size_t)m->nt, 1);  /* 組の代表 : 1 = そのまま、-1 = 裏返す */
	double *vol = (double *)calloc((size_t)m->nt, sizeof(double));      /* 組ごとの符号付き容積 */
	int i, t, bad = -1;
	if (!st || !vol) {
		ga_err(g, "out of memory (room mesh)");
		free(st);
		free(vol);
		return 1;
	}
	*ncomp = *nspace = 0;
	for (i = 0; i < m->nt; i++) {
		double a[3], b[3];
		int w, ia, ib, r;
		t = so[i].t;
		r = uf_find(uf, t);
		if (st[r] || thin(m, t)) continue;
		side_point(m, t, GA_MESH_SIDE, a);
		side_point(m, t, -GA_MESH_SIDE, b);
		ia = crossings(m, a, mdirs[0], &w) & 1;
		ib = crossings(m, b, mdirs[0], &w) & 1;
		if (ia == ib) continue;                /* 他の面と接している。別の三角形で調べる */
		st[r] = ia ? 1 : -1;
	}
	for (t = 0; t < m->nt; t++) {
		const int r = uf_find(uf, t);
		if (r == t) (*ncomp)++;
		if (!st[r] && !thin(m, t) && bad < 0) bad = t;
		if (st[r] < 0) {
			const int x = m->t[3 * t + 1], y = nb[3 * t];
			m->t[3 * t + 1] = m->t[3 * t + 2];
			m->t[3 * t + 2] = x;
			nb[3 * t] = nb[3 * t + 2];             /* 辺 0 と辺 2 が入れ替わる */
			nb[3 * t + 2] = y;
			tri_normal(m, t);
		}
		vol[r] -= m->area[t] * mdot(vert(m, t, 0), m->n + 3 * (size_t)t);
	}
	for (t = 0; t < m->nt; t++) if (vol[t] > 0.0) (*nspace)++;     /* 外側を囲む面の数 */
	free(st);
	free(vol);
	if (bad >= 0) {
		const double *p = vert(m, bad, 0);
		ga_err(g, ".ofdx acoustic.room.mesh: a surface near (%.4g, %.4g, %.4g) m coincides "
		       "everywhere with another surface (a wall of zero thickness) — remove one of "
		       "them", p[0], p[1], p[2]);
		return 1;
	}
	return 0;
}

/* 線分 a -> b が、面を突き抜けているか (突き抜けた三角形と点 X、無ければ -1)。両端が面から
 * 2 GA_MESH_PLANE より離れ、交点が三角形の辺からも同じだけ内側にあるものに限る :
 * 床に立つ柱の稜線のように、面の上で終わる・面に沿う線分は数えない */
static int pierced(const ga_mesh_t *m, const double a[3], const double b[3], double X[3])
{
	const double eps = 2.0 * GA_MESH_PLANE;
	double d[3], inv[3];
	int st[GA_MESH_STACK], sp = 0, i, j, k;
	for (k = 0; k < 3; k++) d[k] = b[k] - a[k];
	inv_dir(d, inv);
	st[sp++] = 0;
	while (sp > 0) {
		const int id = st[--sp];
		const ga_mnode_t *n = &m->node[id];
		if (!box_hit(n, a, inv, 0.0, 1.0)) continue;
		if (n->right >= 0) {
			st[sp++] = n->right;
			st[sp++] = id + 1;
			continue;
		}
		for (i = n->start; i < n->start + n->count; i++) {
			const int q = m->ord[i];
			double x, u, v, det, w[3];
			if (tri_cross(m, q, a, d, 0.0, &x, &u, &v, &det) == 0) continue;
			det = fabs(det);
			if (x * det < 2.0 * eps * m->area[q] || (1.0 - x) * det < 2.0 * eps * m->area[q])
				continue;
			w[0] = 1.0 - u - v; w[1] = u; w[2] = v;        /* 頂点 j の重み = 対辺からの距離 / 高さ */
			for (j = 0; j < 3; j++) {
				const double *p = vert(m, q, (j + 1) % 3), *r = vert(m, q, (j + 2) % 3);
				double e[3];
				for (k = 0; k < 3; k++) e[k] = r[k] - p[k];
				if (w[j] * 2.0 * m->area[q] < eps * sqrt(mdot(e, e))) break;
			}
			if (j < 3) continue;
			for (k = 0; k < 3; k++) X[k] = a[k] + x * d[k];
			return q;
		}
	}
	return -1;
}

/* 面どうしが突き抜けていないか (どちらかの三角形の辺が、もう一方を貫く) と、どの
 * 三角形も表 (法線の側) が室の中・裏が外になっているか。床に置いた柱の底のように別の
 * 面と接している所は両側とも外になり、音は届かないので差し支えない */
static int check_sides(ga_t *g, const int *nb)
{
	const ga_mesh_t *m = g->mesh;
	double a[3], b[3];
	int t, k, bad = -1, ntouch = 0;
	for (t = 0; t < m->nt && bad < 0; t++)
		for (k = 0; k < 3 && bad < 0; k++) {
			const int i = m->t[3 * t + k], j = m->t[3 * t + (k + 1) % 3];
			if (i == j || (nb[3 * t + k] >= 0 && nb[3 * t + k] < t)) continue;   /* 隣で調べた */
			bad = pierced(m, m->v + 3 * (size_t)i, m->v + 3 * (size_t)j, a);
		}
	for (t = 0; t < m->nt && bad < 0; t++) {
		int wa, wb;
		if (thin(m, t)) continue;
		side_point(m, t, GA_MESH_SIDE, a);
		side_point(m, t, -GA_MESH_SIDE, b);
		crossings(m, a, mdirs[0], &wa);
		crossings(m, b, mdirs[0], &wb);
		if (wa == 1 && wb == 0) continue;
		wa = winding(m, a);
		wb = winding(m, b);
		if (wa == 1 && wb == 0) continue;
		if (wa == 0 && wb == 0) { ntouch++; continue; }
		if (wa == 1 && wb == 1) {
			ga_err(g, ".ofdx acoustic.room.mesh: two surfaces coincide near (%.4g, %.4g, "
			       "%.4g) m and form a wall of zero thickness — remove both to join the "
			       "two spaces, or give the wall a thickness", a[0], a[1], a[2]);
			return 1;
		}
		bad = t;
	}
	if (bad >= 0) {
		ga_err(g, ".ofdx acoustic.room.mesh: surfaces cross each other near (%.4g, "
		       "%.4g, %.4g) m (triangle %d of parts[%d]) — merge the solids into one "
		       "surface first", a[0], a[1], a[2], bad - m->pt[m->part[bad]].t0, m->part[bad]);
		return 1;
	}
	if (ntouch > 0)
		ga_log(g, "room mesh: %d triangle(s) touch another surface (no sound reaches "
		       "them, but their area counts in S)", ntouch);
	return 0;
}

/* 同じ平面でつながる三角形をまとめる (部位をまたがない)。まとめた面が鏡像法の
 * 反射面になる。smooth の部位は対象外 */
static int make_groups(ga_t *g, const int *nb, const mord_t *so)
{
	ga_mesh_t *m = g->mesh;
	int *stk = (int *)malloc((size_t)m->nt * sizeof(int));
	int i, j, k, ng = 0, nt = 0;
	m->grp = (int *)malloc((size_t)m->nt * sizeof(int));
	m->gtri = (int *)malloc((size_t)m->nt * sizeof(int));
	m->gstart = (int *)malloc(((size_t)m->nt + 1) * sizeof(int));
	if (!stk || !m->grp || !m->gtri || !m->gstart) goto oom;
	for (i = 0; i < m->nt; i++) m->grp[i] = -1;
	for (i = 0; i < m->nt; i++) {              /* 部位ごと、大きい三角形から */
		const int s = so[i].t;
		const double *ns = m->n + 3 * (size_t)s, d0 = mdot(ns, vert(m, s, 0));
		int sp = 0;
		if (m->pt[m->part[s]].smooth || m->grp[s] >= 0 || m->area[s] < GA_MESH_AMIN) continue;
		m->gstart[ng] = nt;
		m->grp[s] = ng;
		stk[sp++] = s;
		while (sp > 0) {
			const int t = stk[--sp];
			m->gtri[nt++] = t;
			for (j = 0; j < 3; j++) {
				const int u = nb[3 * t + j];
				if (u < 0 || m->grp[u] >= 0 || m->part[u] != m->part[s] ||
				    m->area[u] < GA_MESH_AMIN ||
				    (mdot(ns, m->n + 3 * (size_t)u) < 0.9999 && !thin(m, u)))
					continue;
				for (k = 0; k < 3; k++)
					if (fabs(mdot(ns, vert(m, u, k)) - d0) > GA_MESH_PLANE) break;
				if (k < 3) continue;
				m->grp[u] = ng;
				stk[sp++] = u;
			}
		}
		ng++;
	}
	m->gstart[ng] = nt;
	m->ngrp = ng;
	free(stk);
	stk = NULL;
	m->gbox = (double *)malloc((size_t)(ng > 0 ? ng : 1) * 6 * sizeof(double));
	if (!m->gbox) goto oom;
	for (i = 0; i < ng; i++) {
		double *bb = m->gbox + 6 * (size_t)i;
		for (k = 0; k < 3; k++) { bb[k] = 1e300; bb[3 + k] = -1e300; }
		for (j = m->gstart[i]; j < m->gstart[i + 1]; j++) {
			int q;
			for (q = 0; q < 3; q++)
				for (k = 0; k < 3; k++) {
					const double x = vert(m, m->gtri[j], q)[k];
					if (x < bb[k]) bb[k] = x;
					if (x > bb[3 + k]) bb[3 + k] = x;
				}
		}
		for (k = 0; k < 3; k++) { bb[k] -= GA_MESH_PLANE; bb[3 + k] += GA_MESH_PLANE; }
	}
	return 0;
oom:
	free(stk);
	ga_err(g, "out of memory (room mesh faces)");
	return 1;
}

/* 部位ごとの折れ目の角度を調べ、smooth の部位の頂点の法線を作る。角 (30 度を超える
 * 折れ目) と部位の境をまたいでは平均しない。粗すぎる smooth と、smooth でない曲面
 * らしい部位に警告を出す */
static int make_normals(ga_t *g, const int *nb)
{
	ga_mesh_t *m = g->mesh;
	const double deg = 180.0 / GA_PI;
	int *uf = NULL, *bend = NULL, i, j, k, p, any = 0;
	double *acc = NULL;
	for (p = 0; p < m->np; p++) any |= m->pt[p].smooth;
	if (any) {
		uf = (int *)malloc(3 * (size_t)m->nt * sizeof(int));
		acc = (double *)calloc(9 * (size_t)m->nt, sizeof(double));
		m->vn = (double *)malloc(9 * (size_t)m->nt * sizeof(double));
		if (!uf || !acc || !m->vn) goto oom;
		for (i = 0; i < 3 * m->nt; i++) uf[i] = i;
	}
	bend = (int *)calloc((size_t)(m->ngrp > 0 ? m->ngrp : 1), sizeof(int));
	if (!bend) goto oom;
	for (i = 0; i < 3 * m->nt; i++) {          /* 隣り合う 2 枚の角度 */
		const int t = i / 3, u = nb[i];
		double c, a;
		if (u <= t || m->part[u] != m->part[t] || thin(m, t) || thin(m, u)) continue;
		c = mdot(m->n + 3 * (size_t)t, m->n + 3 * (size_t)u);
		a = acos((c > 1.0) ? 1.0 : (c < -1.0) ? -1.0 : c) * deg;
		if (!m->pt[m->part[t]].smooth) {
			if (m->grp[t] != m->grp[u] && a < GA_MESH_FACET)
				bend[m->grp[t]] = bend[m->grp[u]] = 1;
			continue;
		}
		if (a > GA_MESH_CREASE) { m->pt[m->part[t]].ncrease++; continue; }
		if (a > m->pt[m->part[t]].maxbend) m->pt[m->part[t]].maxbend = a;
		for (j = 0; j < 2; j++) {              /* 辺の両端の頂点で法線をつなぐ */
			const int x = m->t[3 * t + (i % 3 + j) % 3];
			for (k = 0; k < 3; k++)
				if (m->t[3 * u + k] == x) uf_join(uf, 3 * t + (i % 3 + j) % 3, 3 * u + k);
		}
	}
	if (any) {
		for (i = 0; i < 3 * m->nt; i++) {      /* 頂点での角度を重みに平均する */
			const int t = i / 3, r = uf_find(uf, i);
			const double *a = vert(m, t, i % 3), *b = vert(m, t, (i % 3 + 1) % 3);
			const double *c = vert(m, t, (i % 3 + 2) % 3);
			double e1[3], e2[3], l, w;
			if (thin(m, t)) continue;
			for (k = 0; k < 3; k++) { e1[k] = b[k] - a[k]; e2[k] = c[k] - a[k]; }
			l = mdot(e1, e2) / sqrt(mdot(e1, e1) * mdot(e2, e2));
			w = acos((l > 1.0) ? 1.0 : (l < -1.0) ? -1.0 : l);
			for (k = 0; k < 3; k++) acc[3 * (size_t)r + k] += w * m->n[3 * (size_t)t + k];
		}
		for (i = 0; i < 3 * m->nt; i++) {
			const double *q = acc + 3 * (size_t)uf_find(uf, i);
			const double l = sqrt(mdot(q, q));
			for (k = 0; k < 3; k++)
				m->vn[3 * (size_t)i + k] = (l > 0.0) ? q[k] / l : m->n[3 * (size_t)(i / 3) + k];
		}
	}
	for (i = 0; i < m->ngrp; i++) if (bend[i]) m->pt[m->part[m->gtri[m->gstart[i]]]].nbend++;
	free(uf);
	free(acc);
	free(bend);
	return 0;
oom:
	free(uf);
	free(acc);
	free(bend);
	ga_err(g, "out of memory (room mesh normals)");
	return 1;
}

/* メッシュの範囲が .ofd のメッシュ範囲より 1 セル以上内側か。幾何音響は格子を
 * 使わないが、同じ入力を両ソルバーが同じように受け付けるために調べる */
static int check_range(ga_t *g)
{
	const ga_mesh_t *m = g->mesh;
	const double lo[3] = { g->x0, g->y0, g->z0 }, hi[3] = { g->x1, g->y1, g->z1 };
	const double dx = g->dxmin, tol = 1e-6 * dx;
	int k;
	for (k = 0; k < 3; k++)
		if (m->lo[k] < lo[k] + dx - tol || m->hi[k] > hi[k] - dx + tol) {
			ga_err(g, "the room mesh spans [%.6g, %.6g] m in %c, but the .ofd mesh range "
			       "is [%.6g, %.6g] m — it must be at least one cell (%.4g m) wider on "
			       "each side", m->lo[k], m->hi[k], "xyz"[k], lo[k], hi[k], dx);
			return 1;
		}
	return 0;
}

/* ── 回折する稜線 (ga_diffr.c) ── */

static int ridge_cmp(const void *x, const void *y)
{
	const ga_ridge_t *p = (const ga_ridge_t *)x, *q = (const ga_ridge_t *)y;
	if (p->gA != q->gA) return (p->gA < q->gA) ? -1 : 1;
	if (p->gB != q->gB) return (p->gB < q->gB) ? -1 : 1;
	if (p->a != q->a) return (p->a < q->a) ? -1 : 1;
	return (p->b > q->b) - (p->b < q->b);
}

/* 面の法線 : 平らな組は最も大きい三角形のもの (細い三角形の法線は丸めで決まる) */
static const double *face_normal(const ga_mesh_t *m, int t)
{
	return m->n + 3 * (size_t)(m->grp[t] >= 0 ? m->gtri[m->gstart[m->grp[t]]] : t);
}

/* 辺 r の続き q (同じ 2 面の間で、r の終点から始まる) を 1 本にできるか */
static int ridge_joins(const ga_ridge_t *r, const ga_ridge_t *q)
{
	if (r->gA < 0 || r->gB < 0 || r->gA != q->gA || r->gB != q->gB || r->b != q->a || r->a == q->b)
		return 0;
	return seg_dist2(r->p1, r->p0, q->p1) <= GA_MESH_PLANE * GA_MESH_PLANE;
}

int ga_mesh_ridges(const ga_mesh_t *m, ga_ridge_t **out, int *n, int *nodd, int *nbad)
{
	const double cr = cos(GA_MESH_CREASE * GA_PI / 180.0);
	ga_ridge_t *r = NULL;
	int i, j, k, no = 0, cap = 0, again;
	*out = NULL;
	*n = *nodd = *nbad = 0;
	for (i = 0; i < 3 * m->nt; i++) {
		const int t = i / 3, a = m->t[i], b = m->t[3 * t + (i % 3 + 1) % 3], u = m->nb[i];
		const double *nA, *nB;
		double e[3], tB[3], l, c, down;
		ga_ridge_t *q;
		if (a == b || m->area[t] < GA_MESH_AMIN) continue;
		if (u < 0 || m->area[u] < GA_MESH_AMIN) { (*nbad)++; continue; }
		if (u < t || (m->grp[t] >= 0 && m->grp[t] == m->grp[u])) continue;
		nA = face_normal(m, t);
		nB = face_normal(m, u);
		c = mdot(nA, nB);
		if (c > cos(0.1 * GA_PI / 180.0)) continue;            /* ほぼ同じ平面 */
		/* 曲面の部位は、30 度を超える折れ目だけが角 (反射の法線の平均と同じ規則) */
		if (c >= cr && (m->grp[t] < 0 || m->grp[u] < 0)) continue;
		for (k = 0; k < 3; k++) e[k] = m->v[3 * (size_t)a + k] - m->v[3 * (size_t)b + k];
		l = sqrt(mdot(e, e));
		if (!(l > 0.0)) continue;
		mcross(nB, e, tB);                                     /* 面 B の中へ向かう */
		down = mdot(tB, nA) / l;
		if (down >= 0.0) {                                     /* 凹んだ角 : 180 度 / 整数なら回折しない */
			const double x = GA_PI / (GA_PI - acos((c < -1.0) ? -1.0 : c));
			if (fabs(x - floor(x + 0.5)) > 1e-3) (*nodd)++;
			continue;
		}
		if (no >= cap) {
			const int nc = cap ? 2 * cap : 64;
			ga_ridge_t *x = (ga_ridge_t *)realloc(r, (size_t)nc * sizeof(ga_ridge_t));
			if (!x) { free(r); return 1; }
			r = x;
			cap = nc;
		}
		q = &r[no++];
		{       /* 面の番号の小さい方を A にそろえる (分かれた辺をつなぐため) */
			const int sw = m->grp[u] < m->grp[t];
			const int p = sw ? b : a, s = sw ? a : b;
			q->a = p;
			q->b = s;
			q->gA = m->grp[sw ? u : t];
			q->gB = m->grp[sw ? t : u];
			q->tA = sw ? u : t;
			q->tB = sw ? t : u;
			memcpy(q->p0, m->v + 3 * (size_t)p, sizeof(q->p0));
			memcpy(q->p1, m->v + 3 * (size_t)s, sizeof(q->p1));
			memcpy(q->nA, sw ? nB : nA, sizeof(q->nA));
			memcpy(q->nB, sw ? nA : nB, sizeof(q->nB));
		}
	}
	/* 三角形の分割で切れた、まっすぐな辺をつなぐ */
	if (no > 0) qsort(r, (size_t)no, sizeof(ga_ridge_t), ridge_cmp);
	for (i = 0; i < no; i++) {
		if (r[i].a < 0) continue;
		do {
			again = 0;
			for (j = 0; j < no; j++) {
				if (r[j].gA != r[i].gA || r[j].gB != r[i].gB) {
					if (r[j].gA > r[i].gA) break;
					continue;
				}
				if (j == i || r[j].a < 0 || !ridge_joins(&r[i], &r[j])) continue;
				r[i].b = r[j].b;
				memcpy(r[i].p1, r[j].p1, sizeof(r[i].p1));
				r[j].a = -1;
				again = 1;
			}
		} while (again);
	}
	for (i = 0, j = 0; i < no; i++) if (r[i].a >= 0) r[j++] = r[i];
	*out = r;
	*n = j;
	return 0;
}

int ga_mesh_prepare(ga_t *g)
{
	ga_mesh_t *m = g->mesh;
	const size_t nt = (size_t)m->nt;
	int *nb = NULL, *uf = NULL, i, k, t, nz = 0, ncomp = 0, nspace = 0, rc = 1;
	double *cen = NULL, c0[3];
	mord_t *so = NULL;

	if (check_input(g)) return 1;
	m->n = (double *)malloc(3 * nt * sizeof(double));
	m->area = (double *)malloc(nt * sizeof(double));
	m->ord = (int *)malloc(nt * sizeof(int));
	m->surf = (int *)calloc(nt, sizeof(int));
	m->node = (ga_mnode_t *)malloc(2 * nt * sizeof(ga_mnode_t));
	nb = m->nb = (int *)malloc(3 * nt * sizeof(int));
	uf = (int *)malloc(nt * sizeof(int));
	cen = (double *)malloc(3 * nt * sizeof(double));
	so = (mord_t *)malloc(nt * sizeof(mord_t));
	if (!m->n || !m->area || !m->ord || !m->surf || !m->node || !nb || !uf || !cen || !so) {
		ga_err(g, "out of memory (room mesh, %d triangles)", m->nt);
		goto done;
	}
	for (k = 0; k < 3; k++) { m->lo[k] = 1e300; m->hi[k] = -1e300; }
	for (t = 0; t < m->nt; t++) {
		tri_normal(m, t);
		if (m->area[t] < GA_MESH_AMIN) nz++;
		for (k = 0; k < 3; k++) {
			double s = 0.0;
			for (i = 0; i < 3; i++) {
				const double x = vert(m, t, i)[k];
				if (x < m->lo[k]) m->lo[k] = x;
				if (x > m->hi[k]) m->hi[k] = x;
				s += x;
			}
			cen[3 * (size_t)t + k] = s / 3.0;
		}
		so[t].part = m->part[t];
		so[t].t = t;
		so[t].area = m->area[t];
	}
	if (check_edges(g, nb, uf)) goto done;
	for (t = 0, i = 0; t < m->nt; t++) if (m->area[t] >= GA_MESH_AMIN) m->ord[i++] = t;
	if (i < 4) {
		ga_err(g, ".ofdx acoustic.room.mesh has no volume (all triangles are degenerate)");
		goto done;
	}
	m->nord = i;
	tree_build(m, m->ord, m->node, &m->nnode, cen, 0, i);
	qsort(so, nt, sizeof(mord_t), ord_cmp);
	if (orient(g, uf, nb, so, &ncomp, &nspace) || check_sides(g, nb) || check_range(g)) goto done;
	if (make_blockers(g, cen)) goto done;

	/* 容積 : 閉じた面の発散定理 V = -(1/3) sum A (x . n) (n は室の側)。原点は中央 */
	m->vol = m->stot = 0.0;
	for (k = 0; k < 3; k++) c0[k] = 0.5 * (m->lo[k] + m->hi[k]);
	for (t = 0; t < m->nt; t++) {
		const double *a = vert(m, t, 0), *n = m->n + 3 * (size_t)t;
		m->vol -= m->area[t] * ((a[0] - c0[0]) * n[0] + (a[1] - c0[1]) * n[1]
		                        + (a[2] - c0[2]) * n[2]) / 3.0;
		m->stot += m->area[t];
		m->pt[m->part[t]].area += m->area[t];
	}
	g->vol = m->vol;
	g->area = m->stot;
	if (make_groups(g, nb, so) || make_normals(g, nb)) goto done;

	ga_log(g, "room mesh: %d triangles, %d vertices, %d part(s), %d closed surface(s) — "
	       "V = %.6g m^3, S = %.6g m^2, %d flat faces for the image sources; the walls of "
	       "the .ofd mesh range are not used", m->nt, m->nv, m->np, ncomp, m->vol, m->stot,
	       m->ngrp);
	if (nz > 0)
		ga_log(g, "room mesh: %d triangle(s) without area are ignored", nz);
	if (nspace > 1)
		ga_log(g, "warning: the room mesh encloses %d separate spaces — V and S are their "
		       "sum, and no sound passes between them", nspace);
	for (i = 0; i < m->np; i++) {
		const ga_mpart_t *q = &m->pt[i];
		ga_log(g, "room mesh: part #%d%s%s: role %d, %d triangles, %.6g m^2%s", i + 1,
		       q->name[0] ? " " : "", q->name, q->role, q->nt, q->area,
		       q->smooth ? ", curved (smooth): no image sources, the rays carry its "
		                   "reflections" : "");
		if (q->smooth && q->ncrease > 0)
			ga_log(g, "room mesh: part #%d: %d edge(s) bend by more than %g degrees and "
			       "stay sharp", i + 1, q->ncrease, GA_MESH_CREASE);
		if (q->smooth && q->maxbend > GA_MESH_COARSE + GA_MESH_COARSE_TOL)
			ga_log(g, "warning: room mesh part #%d%s%s: neighbouring triangles of this "
			       "curved surface differ by up to %.3g degrees — too coarse for a correct "
			       "reflection level (use %g degrees or less)", i + 1,
			       q->name[0] ? " " : "", q->name, q->maxbend, GA_MESH_COARSE);
		if (!q->smooth && q->nbend >= 4)
			ga_log(g, "warning: room mesh part #%d%s%s looks like a curved surface split "
			       "into flat faces (%d faces bend by less than %g degrees). Their image "
			       "sources add up to a reflection that is several dB too strong — set "
			       "\"smooth\": true for it", i + 1, q->name[0] ? " " : "", q->name,
			       q->nbend, GA_MESH_FACET);
	}
	rc = 0;
done:
	free(uf);
	free(cen);
	free(so);
	return rc;
}

void ga_mesh_free(ga_t *g)
{
	ga_mesh_t *m = g->mesh;
	if (!m) return;
	free(m->v);
	free(m->t);
	free(m->part);
	free(m->pt);
	free(m->n);
	free(m->area);
	free(m->vn);
	free(m->ord);
	free(m->node);
	free(m->bord);
	free(m->bnode);
	free(m->grp);
	free(m->gstart);
	free(m->gtri);
	free(m->gbox);
	free(m->surf);
	free(m->nb);
	free(m);
	g->mesh = NULL;
}
