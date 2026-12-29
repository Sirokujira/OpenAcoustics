/* ga_trace.c — 早期反射 (鏡像法) と後期残響 (光線追跡)
 *
 * ── 鏡像法 (ga_images) ────────────────────────────────────────────
 * 反射面は有限の平面の集合 surf[] : 室の 6 面 + 箱の障害物の 6 面 (軸平行の
 * 矩形) + 三角柱・角錐台の面 (一般の平面凸多角形)。この集合に対する
 * **一般化された鏡像法**なので、室壁だけの経路も、障害物を含む経路
 * (壁→衝立→受音点 など) も同じ手順で扱える。軸平行の面の鏡映は 1 座標の
 * 反転、一般の平面は法線方向の反転。曲面 (楕円体・楕円柱・円錐台) は鏡面像を
 * 作れないので面集合に入らない (その反射は光線追跡が受け持つ — 下記)。
 * 三角形メッシュの室 (ga_mesh.c) では、室の 6 面の代わりに、同じ平面でつながる
 * 三角形の組が 1 枚ずつ入る。曲面を平らな面で近似した部位 (smooth) は入れない :
 * 面を細かくするほど隣の像がほぼ同時に届いて振幅で足し合わさり、強くなりすぎる。
 * 凹んだ室では壁も音を遮るので、3 の交差判定に室の三角形も加える。
 *
 *   1. 音源から始めて、面 s の音場側にある像だけを s で鏡映して深さを進める
 *      (Borish の枝刈り : 面の裏側にある像は、その面では反射できない)。
 *   2. 各ノードで受音点から逆追跡し、反射点が**その面の矩形の内側**に
 *      落ちるかを確かめる (可視性判定の前半 = 有限面の判定)。
 *   3. 復元した折れ線の全区間を障害物の実形状と交差判定する
 *      (可視性判定の後半 = 遮蔽。ga_shape.c)。
 * 直方体だけの室ではこれは Allen–Berkley の閉形式と厳密に一致する
 * (次数 3 で像は 63 個)。
 *
 * 振幅 (バンド別) :
 *   A_b = 1/(4 pi r) * prod_k R_k,b * prod_k sqrt(1 - s_k) * 10^(-a_b r / 20)
 *   - 1/(4 pi r) : 自由音場の直接音を 1/(4 pi r) に正規化する規約
 *     (FDTD 側と合成するときの共通規約)。像でも経路長 r で同じ形になる。
 *   - R_k,b : 反射 k の圧力反射係数。角度依存吸音が off なら sqrt(1-alpha)、
 *     on なら局所反応の R(theta) = (zeta cos - 1)/(zeta cos + 1)。
 *     軸平行の面だけの経路では展開空間の経路が 1 本の直線で、軸 a の面での
 *     cos(theta) はどの反射でも |u_a| (u = 展開直線の単位方向) で与えられる。
 *     一般の平面を含む経路では鏡映で方向が回るので、復元した実経路の各区間
 *     から入射角を求める。
 *   - sqrt(1 - s_k,b) : 面ごと (バンド別) の散乱係数で鏡面成分から抜ける分。
 *   - 10^(-a_b r/20) : ISO 9613-1 の空気吸収 (音圧レベル a_b [dB/m])。
 *   到達時刻は t = r/c。t = 0 は音源発火時刻なので遅延は入れない。
 *
 * ── 光線追跡 (ga_rays) ────────────────────────────────────────────
 * 方向は球面フィボナッチ格子 (決定的な準一様分布 — 乱数は使わない)。
 *   z_i = 1 - (2i+1)/N,  phi_i = i * pi (3 - sqrt(5))
 * 各レイはバンド別エネルギー w_b を運び、面で R^2 を、空気中で exp(-m_b s) を
 * 掛ける。反射する面は鏡像法と同じ surf[] なので、吸音・散乱係数・角度依存の
 * 扱いが両者で完全に一致する。
 *
 * 検出は半径 R の受音球の通過本数で行う。自由音場で N 本のレイのうち
 * 球を通過するのは N R^2/(4 r^2) 本、1 本あたりのエネルギーは 1/N なので
 * 通過エネルギー和 = I * pi R^2 (I = 1/(4 pi r^2))。本ソルバーの振幅規約
 * A = 1/(4 pi r) では A^2 = I/(4 pi) なので、通過 1 本あたりの寄与は
 *   dE = (1/N) * w_b / (4 pi^2 R^2)
 * となる (自由音場で dE の総和が厳密に 1/(4 pi r)^2 になることで検算できる)。
 *
 * 二重計上の回避 : 鏡像法が厳密に受け持つ経路 — 反射回数が order 以下で
 * 一度も拡散反射しておらず、曲面に一度も当たっていない鏡面経路 — はレイ側で
 * 検出しない。平面の障害物の面は鏡像法の対象なので、条件は「次数」「拡散
 * したか」「曲面に当たったか」の 3 つで決まる (曲面経路は鏡像法に無いので
 * レイが数えないと取りこぼす)。
 * 散乱係数 s_b のぶんは鏡像の振幅から面ごと・バンドごとに sqrt(1-s_b) で
 * 抜いてあり、レイ側は重み付き抽選 (下記) で期待値どおり s_b / (1-s_b) を
 * 運ぶので、「鏡面成分 = 鏡像法、拡散成分 = レイ」で過不足なく 1 回ずつ
 * 数えられる。
 *
 * 拡散反射 (Lambert) : 散乱係数は面ごと・バンド別 (.ofdx の absorption 行の
 * scattering、省略時は acoustic.ga.scattering — どちらも数値か配列)。
 * 抽選は基準確率 sref (バンド平均) で 1 回、バンド別はエネルギーの
 * 重み付けで実現する (ga.h と反射処理のコメント参照)。
 *
 * 三角形メッシュの室 : 室壁までの距離を ga_mesh_hit (木で探す) で求めるほかは同じ。
 * smooth の部位では、三角形の中で補間した法線で反射する。
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ga.h"

#define GA_EPS        1e-9
#define GA_SEG_EPS    1e-6     /* 遮蔽判定で線分の両端を縮める割合 */
#define GA_MAXBOUNCE  200000   /* 退化した幾何での無限ループ止め */
#define GA_PROG_RAYS  45       /* "progress k/50" のうちレイ追跡に割く分 */
#define GA_PROG_TOTAL 50

/* ── 線分 vs AABB (交差すれば 1) ────────────────────────────────
 * 接触 (面上をかすめる・面で反射する) を遮蔽と誤判定しないよう、箱をごく
 * 僅かに縮め、線分の両端も縮めてから判定する。 */
static int seg_hits_box(const double p0[3], const double p1[3],
                        const double lo[3], const double hi[3])
{
	double tmin = GA_SEG_EPS, tmax = 1.0 - GA_SEG_EPS;
	int i;
	for (i = 0; i < 3; i++) {
		double a = lo[i] + GA_EPS, b = hi[i] - GA_EPS;
		double d = p1[i] - p0[i];
		if (b < a) { a = b = 0.5 * (lo[i] + hi[i]); }
		if (fabs(d) < 1e-15) {
			if (p0[i] < a || p0[i] > b) return 0;
		}
		else {
			double t1 = (a - p0[i]) / d;
			double t2 = (b - p0[i]) / d;
			if (t1 > t2) { double t = t1; t1 = t2; t2 = t; }
			if (t1 > tmin) tmin = t1;
			if (t2 < tmax) tmax = t2;
			if (tmin > tmax) return 0;
		}
	}
	return 1;
}

/* 線分が障害物の内部を通るか。箱は従来どおりの判定 (箱だけの入力の結果は
 * ビット単位で不変)、他の形状は実形状との交差 (ga_shape.c — 両端を
 * GA_SEG_EPS だけ縮め、かすめるだけの接触は遮蔽としない)。 */
static int any_obstacle_hits(const ga_t *g, const double p0[3], const double p1[3])
{
	int n;
	if (g->mesh && ga_mesh_blocks(g->mesh, p0, p1)) return 1;     /* 凹んだ室の壁 */
	for (n = 0; n < g->ngeom; n++) {
		const ga_geom_t *o = &g->geom[n];
		if (!o->ok) continue;
		if (o->kind == GA_SOLID_BOX) {
			if (seg_hits_box(p0, p1, o->lo, o->hi)) return 1;
		}
		else {
			double d[3], t, nrm[3];
			int face;
			d[0] = p1[0] - p0[0]; d[1] = p1[1] - p0[1]; d[2] = p1[2] - p0[2];
			if (ga_solid_entry(o, p0, d, GA_SEG_EPS, 1.0 - GA_SEG_EPS,
			                   &t, nrm, &face))
				return 1;
		}
	}
	return 0;
}

/* 障害物 n が線分を遮るか (any_obstacle_hits の 1 個ぶん) */
int ga_seg_hits(const ga_t *g, int n, const double p0[3], const double p1[3])
{
	const ga_geom_t *o = &g->geom[n];
	double d[3], t, nrm[3];
	int face;
	if (!o->ok) return 0;
	if (o->kind == GA_SOLID_BOX) return seg_hits_box(p0, p1, o->lo, o->hi);
	d[0] = p1[0] - p0[0]; d[1] = p1[1] - p0[1]; d[2] = p1[2] - p0[2];
	return ga_solid_entry(o, p0, d, GA_SEG_EPS, 1.0 - GA_SEG_EPS, &t, nrm, &face);
}

/* 回折の可視性 : any_obstacle_hits と同じ判定で、障害物 skip を除く
 * (稜線の点は自分の形状の表面にあるので、それ自身は遮蔽に数えない —
 * 凸形状は楔の流体側からの経路を遮らない)。 */
int ga_seg_blocked(const ga_t *g, const double p0[3], const double p1[3], int skip)
{
	int n;
	if (g->mesh && ga_mesh_blocks(g->mesh, p0, p1)) return 1;     /* 凹んだ室の壁 */
	for (n = 0; n < g->ngeom; n++) {
		const ga_geom_t *o = &g->geom[n];
		if (n == skip || !o->ok) continue;
		if (o->kind == GA_SOLID_BOX) {
			if (seg_hits_box(p0, p1, o->lo, o->hi)) return 1;
		}
		else {
			double d[3], t, nrm[3];
			int face;
			d[0] = p1[0] - p0[0]; d[1] = p1[1] - p0[1]; d[2] = p1[2] - p0[2];
			if (ga_solid_entry(o, p0, d, GA_SEG_EPS, 1.0 - GA_SEG_EPS,
			                   &t, nrm, &face))
				return 1;
		}
	}
	return 0;
}

/* ── 反射面の基本演算 ───────────────────────────────────────────── */

/* 面 s による鏡映 (軸平行なら 1 座標の反転、一般の平面は法線方向の反転) */
static void surf_mirror(const ga_surf_t *s, const double p[3], double q[3])
{
	q[0] = p[0]; q[1] = p[1]; q[2] = p[2];
	if (s->axis >= 0) {
		q[s->axis] = 2.0 * s->coord - p[s->axis];
	}
	else {
		double h = p[0] * s->n[0] + p[1] * s->n[1] + p[2] * s->n[2] - s->dpl;
		q[0] = p[0] - 2.0 * h * s->n[0];
		q[1] = p[1] - 2.0 * h * s->n[1];
		q[2] = p[2] - 2.0 * h * s->n[2];
	}
}

/* 面 s の音場側から測った符号付き距離 (> 0 なら反射できる側にいる) */
static double surf_front(const ga_surf_t *s, const double p[3])
{
	if (s->axis >= 0) return (p[s->axis] - s->coord) * s->nrm;
	return p[0] * s->n[0] + p[1] * s->n[1] + p[2] * s->n[2] - s->dpl;
}

/* 点 X (面の平面上) が平面凸多角形の内側 (辺を含む) か。頂点は法線の
 * まわりに反時計回り。 */
static int surf_poly_contains(const ga_surf_t *s, const double X[3])
{
	int i;
	double scale = 0.0;
	for (i = 0; i < s->nv; i++) {
		const double *a = s->v[i], *b = s->v[(i + 1) % s->nv];
		double e = fabs(b[0] - a[0]) + fabs(b[1] - a[1]) + fabs(b[2] - a[2]);
		if (e > scale) scale = e;
	}
	for (i = 0; i < s->nv; i++) {
		const double *a = s->v[i], *b = s->v[(i + 1) % s->nv];
		double e[3], r[3], c[3];
		e[0] = b[0] - a[0]; e[1] = b[1] - a[1]; e[2] = b[2] - a[2];
		r[0] = X[0] - a[0]; r[1] = X[1] - a[1]; r[2] = X[2] - a[2];
		c[0] = e[1] * r[2] - e[2] * r[1];
		c[1] = e[2] * r[0] - e[0] * r[2];
		c[2] = e[0] * r[1] - e[1] * r[0];
		if (c[0] * s->n[0] + c[1] * s->n[1] + c[2] * s->n[2]
		    < -1e-12 * scale * scale)
			return 0;
	}
	return 1;
}

/* 入射角 cos(theta) での圧力反射係数 (符号つき — 位相反転も表す) */
static double surf_refl(const ga_t *g, const ga_surf_t *s, int band, double ct)
{
	double zc;
	if (!g->angle_dep) return s->refl[band];
	zc = s->zeta[band] * ct;
	return (zc - 1.0) / (zc + 1.0);
}

/* 回折 (ga_diffr.c) が鏡面反射に使う — 鏡像法と同じ反射係数 */
double ga_surf_refl(const ga_t *g, const ga_surf_t *s, int band, double ct)
{
	return surf_refl(g, s, band, ct);
}

/* 回折 (ga_diffr.c) が使う面の演算 */
void ga_surf_mirror(const ga_surf_t *s, const double p[3], double q[3])
{
	surf_mirror(s, p, q);
}

double ga_surf_front(const ga_surf_t *s, const double p[3])
{
	return surf_front(s, p);
}

int ga_surf_contains(const ga_surf_t *s, const double X[3])
{
	int u, w;
	if (s->mesh) return ga_mesh_contains(s->mesh, s->grp, X);
	if (s->axis < 0) return surf_poly_contains(s, X);
	u = (s->axis + 1) % 3; w = (s->axis + 2) % 3;
	return X[u] >= s->lo[0] && X[u] <= s->hi[0] && X[w] >= s->lo[1] && X[w] <= s->hi[1];
}

/* ── 鏡像法 ─────────────────────────────────────────────────────── */

typedef struct {
	ga_t   *g;
	int     ri;
	double *band;
	double  recv[3];
	double  src[3];
	double  sgain;     /* 音源のゲイン (振幅に掛かる — ADR-0010 Decision 7) */
	const double *sdir; /* 音源の指向性 a_b (GA_NBAND) / NULL = 無指向 (ADR-0014) */
	const double *saim; /* 正規化した向き (sdir があるときだけ) */
	double  sdelay;    /* 音源の発火時刻 [s] (到達は sdelay + r/c) */
	long    nodes, nmax;   /* 調べた像の候補の数と、その上限 */
	int     truncated;
	double *seen;      /* 重複除去 : 1 像あたり x, y, z, depth, 状態 の 5 要素 */
	int     nseen, cseen;
	int     oom;
} imgctx_t;

/* 同じ位置・同じ次数の像に複数の面の並びから到達することがある。
 * 音源と受音点が室の対称面上に厳密に乗っているときの「稜線に落ちる経路」が
 * 典型で、例えば (y+ のあと z+) と (z+ のあと y+) が同じ 1 本の経路を表す。
 * 経路としては 1 本なので、最初に見つけたものだけを採用する。
 * (この重複除去が無いと、対称配置で像が二重計上されるか、逆に稜線判定で
 *  両方とも落ちて像が欠ける。直方体では像の位置と次数が経路を一意に決める。)
 *
 * 戻り値は像の記録 e (e[4] = 0 初めて / 1 採用済み / -1 遮られた)。遮られた並びは
 * 採用済みにしない : 障害物の面が壁に重なっていると、壁 -> 障害物の裏面 -> 壁 と
 * 同じ点で反射する (障害物に遮られる) 並びが、別の実在する経路と同じ位置の像に
 * なることがあり、先に見つけた方で判断すると実在する像を落とす。 */
static double *img_seen(imgctx_t *c, const double I[3], int depth)
{
	double *e;
	int i;
	for (i = 0; i < c->nseen; i++) {
		e = c->seen + 5 * i;
		if ((int)e[3] == depth &&
		    fabs(e[0] - I[0]) < 1e-9 &&
		    fabs(e[1] - I[1]) < 1e-9 &&
		    fabs(e[2] - I[2]) < 1e-9)
			return e;
	}
	if (c->nseen >= c->cseen) {
		int cap = c->cseen ? c->cseen * 2 : 256;
		double *p = (double *)realloc(c->seen, (size_t)cap * 5 * sizeof(double));
		if (!p) { c->oom = 1; return NULL; }   /* 確保できなければ以降は数えない */
		c->seen = p;
		c->cseen = cap;
	}
	e = c->seen + 5 * c->nseen++;
	e[0] = I[0];
	e[1] = I[1];
	e[2] = I[2];
	e[3] = (double)depth;
	e[4] = 0.0;
	return e;
}

/* 深さ depth の像 (chain[depth]) が受音点から見えるかを判定し、見えるなら
 * band[] へ置く。chain[0] = 実音源、chain[k+1] = chain[k] を surf[seq[k]] で
 * 鏡映したもの。 */
static void img_visit(imgctx_t *c, double chain[][3], const int *seq, int depth)
{
	ga_t *g = c->g;
	ga_recv_t *rv = &g->recv[c->ri];
	const double *I = chain[depth];
	double u[3], r, amp[GA_NBAND], gain, ct[GA_ORDER_MAX], *seen;
	double pts[GA_ORDER_MAX + 2][3];
	int i, k, b, general = 0;

	u[0] = c->recv[0] - I[0];
	u[1] = c->recv[1] - I[1];
	u[2] = c->recv[2] - I[2];
	r = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
	if (r < 1e-9) return;
	if (c->sdelay + r / GA_C0 >= g->duration) return;
	u[0] /= r; u[1] /= r; u[2] /= r;

	/* 逆追跡 : 受音点 -> 最後の反射面 -> ... -> 音源。反射点が有限矩形の
	 * 内側に落ちなければ、その像は幾何学的に存在しない。 */
	pts[0][0] = c->recv[0]; pts[0][1] = c->recv[1]; pts[0][2] = c->recv[2];
	for (i = 1; i <= depth; i++) {
		const ga_surf_t *s = &g->surf[seq[depth - i]];
		const double *P = pts[i - 1];
		const double *T = chain[depth - i + 1];
		double den, t, X[3];
		int a = s->axis, uu, vv;
		if (a < 0) {
			/* 一般の平面 (多面体の面) : 直線 P -> T と平面 n.x = dpl の交点が
			 * 多角形の内側に落ちるか */
			const double *nn = s->n;
			double dpp = P[0] * nn[0] + P[1] * nn[1] + P[2] * nn[2];
			den = (T[0] - P[0]) * nn[0] + (T[1] - P[1]) * nn[1]
			    + (T[2] - P[2]) * nn[2];
			if (fabs(den) < 1e-15) return;
			t = (s->dpl - dpp) / den;
			if (!(t > -1e-9 && t < 1.0 - 1e-12)) return;
			if (t < 0.0) t = 0.0;
			X[0] = P[0] + t * (T[0] - P[0]);
			X[1] = P[1] + t * (T[1] - P[1]);
			X[2] = P[2] + t * (T[2] - P[2]);
			if (!ga_surf_contains(s, X)) return;
			pts[i][0] = X[0]; pts[i][1] = X[1]; pts[i][2] = X[2];
			general = 1;
			continue;
		}
		den = T[s->axis] - P[s->axis];
		if (fabs(den) < 1e-15) return;
		t = (s->coord - P[s->axis]) / den;
		/* t = 0 は「前の反射点と同じ場所」= 稜線に落ちる縮退経路。物理的には
		 * 角での 2 回反射で、像としては実在するので許容する (重複は img_seen
		 * が除く)。t >= 1 は反射点が像そのものになる = 実在しない。 */
		if (!(t > -1e-9 && t < 1.0 - 1e-12)) return;
		if (t < 0.0) t = 0.0;
		X[0] = P[0] + t * (T[0] - P[0]);
		X[1] = P[1] + t * (T[1] - P[1]);
		X[2] = P[2] + t * (T[2] - P[2]);
		X[a] = s->coord;
		uu = (a + 1) % 3; vv = (a + 2) % 3;
		if (X[uu] < s->lo[0] || X[uu] > s->hi[0] ||
		    X[vv] < s->lo[1] || X[vv] > s->hi[1]) return;
		pts[i][0] = X[0]; pts[i][1] = X[1]; pts[i][2] = X[2];
	}
	pts[depth + 1][0] = c->src[0];
	pts[depth + 1][1] = c->src[1];
	pts[depth + 1][2] = c->src[2];

	seen = img_seen(c, I, depth);
	if (!seen || seen[4] > 0.0) return;   /* 別の面の並びで到達済みの同一経路 */

	/* 遮蔽 : 復元した折れ線の全区間 */
	for (i = 0; i <= depth; i++) {
		if (any_obstacle_hits(g, pts[i], pts[i + 1])) {
			if (seen[4] == 0.0) rv->nblocked++;
			seen[4] = -1.0;
			return;
		}
	}
	if (seen[4] < 0.0) rv->nblocked--;       /* 遮られた並びと同じ像が、実は見えていた */
	seen[4] = 1.0;

	/* 振幅 : 音源ゲイン・距離減衰・面ごとの反射係数と散乱・空気吸収。
	 * 散乱の sqrt(1-s_b) はバンド一様な面では gain へ (従来とビット等価)、
	 * バンド別の面ではバンドループ内で掛ける。 */
	gain = c->sgain / (4.0 * GA_PI * r);
	for (k = 0; k < depth; k++) {
		const ga_surf_t *s = &g->surf[seq[k]];
		if (!general) {
			ct[k] = fabs(u[s->axis]);       /* 軸平行の面だけ : 展開直線の成分 */
		}
		else {
			/* 一般の平面を含む : 実経路の入射区間 (音源側 -> 反射点) から。
			 * 反射 seq[k] は pts[depth - k]、入射はその 1 つ音源側から来る。 */
			const double *X = pts[depth - k], *Y = pts[depth - k + 1];
			double e[3], el, en;
			e[0] = X[0] - Y[0]; e[1] = X[1] - Y[1]; e[2] = X[2] - Y[2];
			el = sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
			en = (s->axis >= 0) ? e[s->axis]
			   : e[0] * s->n[0] + e[1] * s->n[1] + e[2] * s->n[2];
			ct[k] = (el > 0.0) ? fabs(en) / el : 1.0;
		}
		if (s->suni) gain *= sqrt(1.0 - s->scatter[0]);
	}
	for (b = 0; b < GA_NBAND; b++) {
		double v = gain * pow(10.0, -g->air_db_m[b] * r / 20.0);
		for (k = 0; k < depth; k++) {
			const ga_surf_t *s = &g->surf[seq[k]];
			v *= surf_refl(g, s, b, ct[k]);
			if (!s->suni) v *= sqrt(1.0 - s->scatter[b]);
		}
		amp[b] = v;
	}
	/* 音源の指向性 (ADR-0014) : 放射方向 = 音源から最初の反射点 (直接音なら
	 * 受音点) へ向かう方向。D_b = a_b + (1-a_b) cos を振幅に掛ける (負なら
	 * 背面ローブの極性反転 — 物理どおり)。無指向 (sdir = NULL) は何もしない。 */
	if (c->sdir) {
		double e[3], el, ce;
		e[0] = pts[depth][0] - c->src[0];
		e[1] = pts[depth][1] - c->src[1];
		e[2] = pts[depth][2] - c->src[2];
		el = sqrt(e[0] * e[0] + e[1] * e[1] + e[2] * e[2]);
		ce = (el > 0.0) ? (e[0] * c->saim[0] + e[1] * c->saim[1]
		                   + e[2] * c->saim[2]) / el : 1.0;
		for (b = 0; b < GA_NBAND; b++)
			amp[b] *= c->sdir[b] + (1.0 - c->sdir[b]) * ce;
	}
	/* 全バンドで消えている像は置かない (alpha = 1 の壁など) */
	for (b = 0; b < GA_NBAND; b++)
		if (fabs(amp[b]) > 1e-300) break;
	if (b >= GA_NBAND) return;
	ga_deposit(g, c->band, c->sdelay + r / GA_C0, amp);
	rv->nimage++;
}

static void img_recurse(imgctx_t *c, double chain[][3], int *seq, int depth)
{
	ga_t *g = c->g;
	int si;

	img_visit(c, chain, seq, depth);
	if (depth >= g->order) return;
	for (si = 0; si < g->nsurf; si++) {
		const ga_surf_t *s = &g->surf[si];
		if (!s->img) continue;                 /* 曲面・面積 0 の面 */
		if (depth > 0 && seq[depth - 1] == si) continue;
		if (surf_front(s, chain[depth]) <= 1e-12) continue;
		if (++c->nodes > c->nmax) { c->truncated = 1; return; }
		surf_mirror(s, chain[depth], chain[depth + 1]);
		seq[depth] = si;
		img_recurse(c, chain, seq, depth + 1);
		if (c->truncated) return;
	}
}

int ga_images(ga_t *g, int ri, int si, double *band)
{
	ga_recv_t *rv = &g->recv[ri];
	imgctx_t c;
	double chain[GA_ORDER_MAX + 1][3];
	int seq[GA_ORDER_MAX];

	memset(&c, 0, sizeof(c));
	memset(seq, 0, sizeof(seq));
	c.g = g;
	c.ri = ri;
	c.band = band;
	c.recv[0] = rv->x; c.recv[1] = rv->y; c.recv[2] = rv->z;
	c.src[0] = g->feedpos[3 * si + 0];
	c.src[1] = g->feedpos[3 * si + 1];
	c.src[2] = g->feedpos[3 * si + 2];
	c.sgain  = g->srcgain[si];
	c.sdelay = g->srcdelay[si];
	c.nmax   = g->mesh ? (long)GA_MESH_IMAGE_MAX : GA_IMAGE_NODE_MAX;   /* メッシュ : 次数で抑えてある */
	if (g->srcdir) {
		const double *a = g->srcdir + (size_t)si * GA_NBAND;
		int b, directional = 0;
		for (b = 0; b < GA_NBAND; b++) if (a[b] < 1.0) directional = 1;
		if (directional) { c.sdir = a; c.saim = g->srcaim + 3 * si; }
	}
	chain[0][0] = c.src[0]; chain[0][1] = c.src[1]; chain[0][2] = c.src[2];

	/* nimage/nblocked は加算のみ (リセットとまとめログは ga_synth —
	 * 複数音源では全音源分の合計が受音点の統計になる) */
	img_recurse(&c, chain, seq, 0);
	free(c.seen);

	if (c.oom)
		ga_log(g, "warning: point #%d source #%d: out of memory while "
		       "de-duplicating image sources — some reflections may be missing",
		       ri + 1, si + 1);
	if (c.truncated)
		ga_log(g, "warning: point #%d source #%d: the image-source search hit "
		       "the node limit (%d) — reflections beyond that were not "
		       "enumerated. Lower acoustic.ga.image_order or use fewer "
		       "geometry entries (%d reflecting surfaces).",
		       ri + 1, si + 1, GA_IMAGE_NODE_MAX, g->nsurf);
	return 0;
}

/* ── 拡散反射 (Lambert) ─────────────────────────────────────────
 * 実在の壁は完全な鏡ではなく、凹凸・什器で入射エネルギーの一部を拡散する。
 * 拡散の割合 (散乱係数 s) は面ごとに与える。これは見た目の細部ではなく
 * **残響時間そのもの**に効く : 鏡面反射だけの直方体ではレイの方向余弦が
 * 保存されるため反射回数が方向ごとに固定され、場が混合しない。
 *
 * 方向の抽選は**乱数生成器を使わない**。決定的カウンタ g->qidx に固定の
 * 32 bit 整数ハッシュ (splitmix 系のアバランチ) を掛けて [0,1) を作るだけで、
 * 種も状態も外部に依存しない — 再実行・スレッド数・OS によらず同じ列になる
 * (レイのループは直列で、qidx の進み方も入力だけで決まる)。
 * cos 重み付き半球サンプリング :
 *   cos(theta) = sqrt(u1),  phi = 2 pi u2
 * これは Lambert の余弦則そのもの (放射輝度が方向によらない)。
 *
 * 準乱数列 (Halton) を使わない理由 : 基数 2,3 の基数逆列を連番で引くと、
 * 直方体の反射列と共鳴して平均自由行程が 4V/S から系統的にずれる
 * (10 m 立方体で 6.99 m vs 理論 6.6667 m = +4.8%、残響時間がそのまま
 * 数 % 狂う)。ハッシュ列では 6.655 m と理論値に一致する。 */
static double hash01(uint32_t x)
{
	x ^= x >> 16; x *= 0x7feb352du;
	x ^= x >> 15; x *= 0x846ca68bu;
	x ^= x >> 16;
	return (double)(x >> 8) * (1.0 / 16777216.0);   /* [0,1) — 24 bit */
}

/* 法線 (軸 ax、向き sgn) の半球へ cos 重みで散乱させる */
static void lambert_dir(double d[3], int ax, double sgn, double u1, double u2)
{
	int t1 = (ax + 1) % 3, t2 = (ax + 2) % 3;
	double ct = sqrt(u1);                    /* cos(theta) = sqrt(u1) */
	double st = sqrt((u1 < 1.0) ? (1.0 - u1) : 0.0);
	double ph = 2.0 * GA_PI * u2;
	d[ax] = sgn * ct;
	d[t1] = st * cos(ph);
	d[t2] = st * sin(ph);
}

/* 室内から見た壁までの距離 (最短) と surf[] 添字 (室壁は 0..GA_NWALL-1) */
static double wall_exit(const ga_t *g, const double p[3], const double d[3],
                        int *sidx, int *axis)
{
	double lo[3], hi[3], best = 1e300;
	int i, bs = GA_XP, ba = 0;
	lo[0] = g->x0; lo[1] = g->y0; lo[2] = g->z0;
	hi[0] = g->x1; hi[1] = g->y1; hi[2] = g->z1;
	for (i = 0; i < 3; i++) {
		double t;
		if (d[i] > 1e-15) {
			t = (hi[i] - p[i]) / d[i];
			if (t < best) { best = t; ba = i; bs = 2 * i + 1; }
		}
		else if (d[i] < -1e-15) {
			t = (lo[i] - p[i]) / d[i];
			if (t < best) { best = t; ba = i; bs = 2 * i; }
		}
	}
	*sidx = bs;
	*axis = ba;
	return best;
}

/* 一般の法線 nrm の半球へ cos 重みで散乱させる (曲面・斜めの平面用)。
 * 接平面の基底は法線から決定的に作る (乱数は使わない)。 */
static void lambert_dir_n(double d[3], const double nrm[3], double u1, double u2)
{
	double ct = sqrt(u1);
	double st = sqrt((u1 < 1.0) ? (1.0 - u1) : 0.0);
	double ph = 2.0 * GA_PI * u2, cp = cos(ph), sp = sin(ph);
	double a[3] = { 0.0, 0.0, 0.0 }, t1[3], t2[3], l;
	int k;
	if (fabs(nrm[0]) < 0.9) a[0] = 1.0; else a[1] = 1.0;
	t1[0] = nrm[1] * a[2] - nrm[2] * a[1];
	t1[1] = nrm[2] * a[0] - nrm[0] * a[2];
	t1[2] = nrm[0] * a[1] - nrm[1] * a[0];
	l = sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
	t1[0] /= l; t1[1] /= l; t1[2] /= l;
	t2[0] = nrm[1] * t1[2] - nrm[2] * t1[1];
	t2[1] = nrm[2] * t1[0] - nrm[0] * t1[2];
	t2[2] = nrm[0] * t1[1] - nrm[1] * t1[0];
	for (k = 0; k < 3; k++) d[k] = ct * nrm[k] + st * (cp * t1[k] + sp * t2[k]);
}

/* 障害物への最短入射 (無ければ負を返す)。当たった面の surf[] 添字も返す。
 * 箱は従来どおり軸 *axis (>= 0) を返す。他の形状は *axis = -1 とし、外向き
 * 単位法線を hn に返す (曲面なら当たった点の法線)。 */
static double obstacle_entry(const ga_t *g, const double p[3], const double d[3],
                             double tlimit, int *sidx, int *axis, double hn[3])
{
	double best = -1.0;
	int n, ba = -1, bs = -1;
	for (n = 0; n < g->ngeom; n++) {
		const ga_geom_t *o = &g->geom[n];
		double tnear = -1e300, tfar = 1e300;
		int i, na = -1, nside = 0, hit = 1;
		if (!o->ok || o->surf0 < 0) continue;
		if (o->kind != GA_SOLID_BOX) {
			double t, nrm[3];
			int face;
			if (!ga_solid_entry(o, p, d, 1e-9, tlimit, &t, nrm, &face)) continue;
			if (best < 0.0 || t < best) {
				best = t;
				ba = -1;
				bs = (o->kind == GA_SOLID_POLY) ? o->surf0 + face : o->surf0;
				hn[0] = nrm[0]; hn[1] = nrm[1]; hn[2] = nrm[2];
			}
			continue;
		}
		for (i = 0; i < 3; i++) {
			if (fabs(d[i]) < 1e-15) {
				if (p[i] < o->lo[i] || p[i] > o->hi[i]) { hit = 0; break; }
			}
			else {
				double t1 = (o->lo[i] - p[i]) / d[i];
				double t2 = (o->hi[i] - p[i]) / d[i];
				if (t1 > t2) { double t = t1; t1 = t2; t2 = t; }
				if (t1 > tnear) {
					tnear = t1; na = i;
					nside = (d[i] > 0.0) ? 0 : 1;   /* lo 面 / hi 面 */
				}
				if (t2 < tfar) tfar = t2;
				if (tnear > tfar) { hit = 0; break; }
			}
		}
		if (!hit || na < 0) continue;
		if (tnear <= 1e-9 || tnear >= tfar) continue;
		if (tnear >= tlimit) continue;
		if (best < 0.0 || tnear < best) {
			best = tnear;
			ba = na;
			bs = o->surf0 + 2 * na + nside;
		}
	}
	*axis = ba;
	*sidx = bs;
	return best;
}

int ga_rays(ga_t *g)
{
	const double golden = GA_PI * (3.0 - sqrt(5.0));
	const long total = (long)g->nsrc * g->nrays;
	double lo[3], hi[3];
	int i, sidx, prog = 0;

	lo[0] = g->x0; lo[1] = g->y0; lo[2] = g->z0;
	hi[0] = g->x1; hi[1] = g->y1; hi[2] = g->z1;

	printf("solve: %d rays x %d source(s), image order %d over %d surfaces, "
	       "%d samples at %d Hz, %d receivers (進捗は %d 分割)\n",
	       g->nrays, g->nsrc, g->order, g->nsurf - (g->mesh ? GA_NWALL : 0), g->nsamples,
	       GA_FS, g->nrecv,
	       GA_PROG_TOTAL);
	fflush(stdout);

	for (sidx = 0; sidx < g->nsrc; sidx++) {
	/* 音源ごとのゲイン・遅延 (ADR-0010 Decision 7) :
	 *   - エネルギーは gain^2 重み (後期残響はエネルギー加算なので)
	 *   - レイの時間予算は duration - delay (検出時刻は delay + 経路長/c)
	 * 既定 (gain = 1, delay = 0) は従来とビット等価。 */
	const double sdelay = g->srcdelay[sidx];
	const double sgain2 = g->srcgain[sidx] * g->srcgain[sidx];
	const double smax   = GA_C0 * (g->duration - sdelay);
	const double einit  = sgain2 / (double)g->nrays;
	/* 音源の指向性 (ADR-0014) — 無指向の音源は NULL (従来とビット等価) */
	const double *sdir = NULL, *saim = NULL;
	/* 音源ごとに決定的ハッシュ列を先頭から使う : 単一音源の既定動作と
	 * 一致し、multi_source の各音源も単独実行と同じ列になる */
	g->qidx = 0;
	if (g->srcdir) {
		const double *a = g->srcdir + (size_t)sidx * GA_NBAND;
		int b2, directional = 0;
		for (b2 = 0; b2 < GA_NBAND; b2++) if (a[b2] < 1.0) directional = 1;
		if (directional) { sdir = a; saim = g->srcaim + 3 * sidx; }
	}
	if (smax <= 0.0 || einit <= 0.0) continue;   /* 窓外 / gain = 0 は寄与なし */
	for (i = 0; i < g->nrays; i++) {
		double p[3], d[3], w[GA_NBAND];
		double z, rxy, phi, s = 0.0;
		int nref = 0, scattered = 0, curved = 0, bounce, b;

		z   = 1.0 - (2.0 * i + 1.0) / (double)g->nrays;
		rxy = sqrt((z * z < 1.0) ? (1.0 - z * z) : 0.0);
		phi = golden * (double)i;
		d[0] = rxy * cos(phi);
		d[1] = rxy * sin(phi);
		d[2] = z;
		p[0] = g->feedpos[3 * sidx + 0];
		p[1] = g->feedpos[3 * sidx + 1];
		p[2] = g->feedpos[3 * sidx + 2];
		for (b = 0; b < GA_NBAND; b++) w[b] = einit;
		if (sdir) {   /* 指向性 (ADR-0014) : 発射方向の D_b^2 をエネルギーに */
			const double ce = d[0] * saim[0] + d[1] * saim[1] + d[2] * saim[2];
			for (b = 0; b < GA_NBAND; b++) {
				const double D = sdir[b] + (1.0 - sdir[b]) * ce;
				w[b] = einit * D * D;
			}
		}

		for (bounce = 0; bounce < GA_MAXBOUNCE; bounce++) {
			int wsidx, waxis, osidx, oaxis, sidx, hitaxis;
			double tw, tobs, thit, hn[3] = { 0.0, 0.0, 0.0 };
			double fn[3] = { 0.0, 0.0, 0.0 }, mn[3];   /* メッシュ : 面の法線と補間した法線 */
			int last = 0, r;

			if (g->mesh) {
				const int t = ga_mesh_hit(g->mesh, p, d, &tw, fn, mn);
				if (t < 0) { g->mesh->nlost++; break; }
				if (tw < 1e-300) tw = 1e-300;       /* 角 : 進まずに次の面で反射する */
				wsidx = g->mesh->surf[t];
				waxis = -1;
			}
			else tw = wall_exit(g, p, d, &wsidx, &waxis);
			if (!(tw > 0.0) || tw > 1e299) break;   /* 退化 : 打ち切る */
			tobs = obstacle_entry(g, p, d, tw, &osidx, &oaxis, hn);
			thit = tw;
			sidx = wsidx;
			hitaxis = waxis;
			if (tobs > 0.0 && osidx >= 0) {
				thit = tobs; sidx = osidx; hitaxis = oaxis;
			}
			else if (g->mesh) memcpy(hn, mn, sizeof(hn));
			if (s + thit >= smax) { thit = smax - s; last = 1; }
			if (thit <= 0.0) break;

			/* 受音球の通過。鏡像法が厳密に受け持つ経路 — 次数 order 以下で
			 * 一度も拡散しておらず曲面にも当たっていない鏡面経路 — は数えない
			 * (二重計上の回避)。平面の障害物の面は鏡像法の対象なので条件に
			 * 入らない。曲面は鏡像法に無いので、当たった経路はレイが数える。 */
			if (!(nref <= g->order && !scattered && !curved)) {
				for (r = 0; r < g->nrecv; r++) {
					const ga_recv_t *rv = &g->recv[r];
					double u[3], tc, dist2, rad = rv->radius;
					u[0] = rv->x - p[0]; u[1] = rv->y - p[1]; u[2] = rv->z - p[2];
					tc = u[0] * d[0] + u[1] * d[1] + u[2] * d[2];
					if (tc <= 0.0 || tc >= thit) continue;
					dist2 = (u[0] - tc * d[0]) * (u[0] - tc * d[0])
					      + (u[1] - tc * d[1]) * (u[1] - tc * d[1])
					      + (u[2] - tc * d[2]) * (u[2] - tc * d[2]);
					if (dist2 >= rad * rad) continue;
					{
						double sd = s + tc;
						int bin = (int)((sdelay + sd / GA_C0) / GA_BIN_S);
						double *e;
						if (bin < 0 || bin >= g->nbins) continue;
						e = g->echo + (((size_t)r * g->nbins) + bin) * GA_NBAND;
						for (b = 0; b < GA_NBAND; b++)
							e[b] += w[b] * exp(-g->air_e[b] * tc)
							      / (4.0 * GA_PI * GA_PI * rad * rad);
						g->recv[r].nhit++;
						g->nray_detect++;
					}
				}
			}

			/* 前進 + 空気吸収 */
			for (b = 0; b < GA_NBAND; b++) w[b] *= exp(-g->air_e[b] * thit);
			p[0] += thit * d[0];
			p[1] += thit * d[1];
			p[2] += thit * d[2];
			s += thit;
			g->nbounce++;
			if (last) break;

			/* 反射 : 面の吸音を掛け、割合 s で拡散 (Lambert)、残りは鏡面。
			 * 軸平行の面 (室壁・箱) は従来どおりの経路、他の障害物の面は
			 * 外向き法線 hn でのベクトル演算 (曲面は当たった点の法線)。 */
			{
				const ga_surf_t *sf = &g->surf[sidx];
				int    ax  = hitaxis;
				double sgn = (ax >= 0) ? ((d[ax] > 0.0) ? -1.0 : 1.0) : 1.0;
				double dn  = (ax >= 0) ? 0.0
				           : d[0] * hn[0] + d[1] * hn[1] + d[2] * hn[2];
				double ct  = (ax >= 0) ? fabs(d[ax]) : fabs(dn);
				uint32_t q = (uint32_t)g->qidx * 3u;
				int diffuse = 0;
				const double d0[3] = { d[0], d[1], d[2] };
				if (sf->axis == GA_SURF_CURVED) curved = 1;

				for (b = 0; b < GA_NBAND; b++) {
					double rr = surf_refl(g, sf, b, ct);
					w[b] *= rr * rr;                     /* エネルギー反射率 */
				}
				/* 拡散/鏡面の抽選は基準確率 sref で 1 回 (1 本のレイが
				 * 全バンドを運ぶため)。バンド別の散乱係数は重み付けで実現 :
				 * 拡散枝 w_b *= s_b/sref、鏡面枝 w_b *= (1-s_b)/(1-sref)。
				 * 期待値は各バンドで厳密に s_b / (1-s_b) となり、鏡像側の
				 * sqrt(1-s_b) と過不足なく対応する (二重計上なし)。
				 * バンド一様 (suni) なら重みは厳密に 1 なので掛けない
				 * (従来動作とビット等価)。 */
				if (sf->sref > 0.0)
					diffuse = (hash01(q + 3u) < sf->sref);
				if (diffuse) {
					if (!sf->suni)
						for (b = 0; b < GA_NBAND; b++)
							w[b] *= sf->scatter[b] / sf->sref;
					if (ax >= 0)
						lambert_dir(d, ax, sgn, hash01(q + 1u), hash01(q + 2u));
					else
						lambert_dir_n(d, hn, hash01(q + 1u), hash01(q + 2u));
					scattered = 1;
				}
				else {
					if (!sf->suni)
						for (b = 0; b < GA_NBAND; b++)
							w[b] *= (1.0 - sf->scatter[b]) / (1.0 - sf->sref);
					if (ax >= 0) {
						d[ax] = -d[ax];
					}
					else {
						d[0] -= 2.0 * dn * hn[0];
						d[1] -= 2.0 * dn * hn[1];
						d[2] -= 2.0 * dn * hn[2];
					}
				}
				if (sf->mesh) {
					/* 補間した法線で反射した向きが面の裏へ入る (すれすれの入射) なら、
					 * 三角形そのものの法線でやり直す。以下の「面から離す」も面の法線で */
					if (d[0] * fn[0] + d[1] * fn[1] + d[2] * fn[2] <= 1e-12) {
						if (diffuse)
							lambert_dir_n(d, fn, hash01(q + 1u), hash01(q + 2u));
						else {
							dn = d0[0] * fn[0] + d0[1] * fn[1] + d0[2] * fn[2];
							for (b = 0; b < 3; b++) d[b] = d0[b] - 2.0 * dn * fn[b];
						}
					}
					memcpy(hn, fn, sizeof(hn));
				}
				g->qidx++;
				/* 面から僅かに離して自己交差を避ける */
				if (ax >= 0) {
					p[ax] += sgn * GA_EPS;
					if (sf->wall >= 0) {
						if (p[ax] < lo[ax]) p[ax] = lo[ax];
						if (p[ax] > hi[ax]) p[ax] = hi[ax];
					}
				}
				else {
					p[0] += GA_EPS * hn[0];
					p[1] += GA_EPS * hn[1];
					p[2] += GA_EPS * hn[2];
				}
			}
			nref++;
			{
				double wmax = 0.0;
				for (b = 0; b < GA_NBAND; b++) if (w[b] > wmax) wmax = w[b];
				if (wmax <= GA_ENERGY_FLOOR * einit) break;
			}
		}

		{
			int k = (int)(((long long)((long)sidx * g->nrays + i + 1)
			               * GA_PROG_RAYS) / total);
			while (prog < k) {
				++prog;
				printf("progress %d/%d\n", prog, GA_PROG_TOTAL);
				fflush(stdout);
			}
		}
	}
	}
	while (prog < GA_PROG_RAYS) {
		++prog;
		printf("progress %d/%d\n", prog, GA_PROG_TOTAL);
		fflush(stdout);
	}
	ga_log(g, "ray tracing: %d rays, %ld reflections, %ld receiver-sphere "
	       "detections", g->nrays, g->nbounce, g->nray_detect);
	if (g->mesh && g->mesh->nlost > 0)
		ga_log(g, "warning: %ld ray(s) found no surface of the room mesh and were lost",
		       g->mesh->nlost);
	for (i = 0; i < g->nrecv; i++)
		ga_log(g, "point #%d: %ld ray detections (sphere r = %.4g m)",
		       i + 1, g->recv[i].nhit, g->recv[i].radius);
	return 0;
}
