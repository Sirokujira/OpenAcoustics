/* input_ofdx.c — .ofdx (JSON サイドカー) の acoustic.absorption 読み
 *
 * 必要キーのみを読む自前の tolerant scanner (外部 JSON ライブラリ禁止)。
 * 対象は OpenFDTD-X/src/io/OfdIO.cpp が書く
 *   root.acoustic.absorption = [ { enabled, role, name, area, alpha[6], air_a }, ... ]
 * と、幾何音響側と共有する opt-in の拡張 (feeds / obstacles / room など — それぞれの
 * 関数の説明を参照)。未知キー・未知構造はすべて構文的に読み飛ばす (前方互換)。
 *
 * role の対応 (指示書 / AcousticTab の吸音表) :
 *   4 = Floor    → z-        1 = Ceiling → z+
 *   2 = SideWall → y- と y+   3 = RearWall → x- と x+
 * 他の role と欠落した壁は既定 α = AC_ALPHA_DEFAULT (0.1)。
 * 6 バンド alpha 配列は**そのまま保持**し、境界インピーダンスに使う 1 値は
 * ac_setup が有効帯域 [0, fmax] と重なるバンドだけから決める (acoustic.h)。
 * 同一 role の行が複数あるときは最初の enabled 行を使う。
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "acoustic.h"

/* ── 最小 JSON スキャナ (カーソル前進型) ───────────────────────── */

typedef struct {
	const char *s;    /* 現在位置 */
	const char *end;
} js_t;

static void jws(js_t *j)
{
	while (j->s < j->end && (*j->s == ' ' || *j->s == '\t' ||
	                         *j->s == '\r' || *j->s == '\n'))
		j->s++;
}

static int jpeek(js_t *j)
{
	jws(j);
	return (j->s < j->end) ? (unsigned char)*j->s : -1;
}

static int jexpect(js_t *j, char c)
{
	if (jpeek(j) != c) return 1;
	j->s++;
	return 0;
}

/* 文字列 : 開始の '"' から終端まで進め、out (cap>0 なら) へコピー */
static int jstring(js_t *j, char *out, size_t cap)
{
	size_t n = 0;
	if (jexpect(j, '"')) return 1;
	while (j->s < j->end && *j->s != '"') {
		char c = *j->s++;
		if (c == '\\' && j->s < j->end) {
			c = *j->s++;   /* エスケープは素通し (キー比較にのみ使う) */
			if (c == 'u') {  /* \uXXXX */
				int k;
				for (k = 0; k < 4 && j->s < j->end; k++) j->s++;
				c = '?';
			}
		}
		if (out && n + 1 < cap) out[n++] = c;
	}
	if (out && cap > 0) out[n] = '\0';
	return jexpect(j, '"');
}

static int jnumber(js_t *j, double *v)
{
	char *ep = NULL;
	double d;
	jws(j);
	d = strtod(j->s, &ep);
	if (ep == j->s || ep > j->end) return 1;
	if (v) *v = d;
	j->s = ep;
	return 0;
}

/* 任意の値 1 個を構文的に読み飛ばす (再帰) */
static int jskip(js_t *j)
{
	int c = jpeek(j);
	if (c < 0) return 1;
	if (c == '"') return jstring(j, NULL, 0);
	if (c == '{' || c == '[') {
		char close = (c == '{') ? '}' : ']';
		j->s++;
		if (jpeek(j) == close) { j->s++; return 0; }
		for (;;) {
			if (c == '{') {
				if (jstring(j, NULL, 0)) return 1;
				if (jexpect(j, ':')) return 1;
			}
			if (jskip(j)) return 1;
			if (jpeek(j) == ',') { j->s++; continue; }
			return jexpect(j, close);
		}
	}
	if (c == 't') { if (j->end - j->s >= 4 && !strncmp(j->s, "true", 4))  { j->s += 4; return 0; } return 1; }
	if (c == 'f') { if (j->end - j->s >= 5 && !strncmp(j->s, "false", 5)) { j->s += 5; return 0; } return 1; }
	if (c == 'n') { if (j->end - j->s >= 4 && !strncmp(j->s, "null", 4))  { j->s += 4; return 0; } return 1; }
	return jnumber(j, NULL);
}

static int jbool(js_t *j, int *v)
{
	int c = jpeek(j);
	if (c == 't') { *v = 1; return jskip(j); }
	if (c == 'f') { *v = 0; return jskip(j); }
	return 1;   /* true/false 以外 */
}

/* ── absorption 1 行の解釈 ─────────────────────────────────────── */

typedef struct {
	int    enabled;
	int    role;
	double a[AC_NBAND_OFDX];   /* バンド別吸音率 (125 Hz .. 4 kHz) */
	int    acount;             /* 読めた値の個数 */
} row_t;

static int parse_alpha_array(js_t *j, row_t *row)
{
	if (jexpect(j, '[')) return 1;
	if (jpeek(j) == ']') { j->s++; return 0; }
	for (;;) {
		double v;
		if (jnumber(j, &v)) return 1;
		if (v < 0.0) v = 0.0;
		if (v > 1.0) v = 1.0;
		if (row->acount < AC_NBAND_OFDX) row->a[row->acount] = v;
		row->acount++;
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, ']');
	}
}

static int parse_row(js_t *j, row_t *row)
{
	char key[64];
	int b;
	row->enabled = 1;      /* 欠落キーは既定値 (旧ファイル互換) */
	row->role = 0;
	row->acount = 0;
	for (b = 0; b < AC_NBAND_OFDX; b++) row->a[b] = AC_ALPHA_DEFAULT;
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') { j->s++; return 0; }
	for (;;) {
		double v;
		if (jstring(j, key, sizeof(key))) return 1;
		if (jexpect(j, ':')) return 1;
		if (!strcmp(key, "enabled")) {
			if (jbool(j, &row->enabled)) return 1;
		}
		else if (!strcmp(key, "role")) {
			if (jnumber(j, &v)) return 1;
			row->role = (int)v;
		}
		else if (!strcmp(key, "alpha")) {
			if (parse_alpha_array(j, row)) return 1;
		}
		else {
			if (jskip(j)) return 1;   /* name / area / air_a / 未知キー */
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, '}');
	}
}

/* role → 壁インデックス列。戻り値 = 壁数 */
static int role_walls(int role, int walls[2])
{
	switch (role) {
		case 4: walls[0] = AC_ZM; return 1;                  /* Floor */
		case 1: walls[0] = AC_ZP; return 1;                  /* Ceiling */
		case 2: walls[0] = AC_YM; walls[1] = AC_YP; return 2; /* SideWall */
		case 3: walls[0] = AC_XM; walls[1] = AC_XP; return 2; /* RearWall */
		default: return 0;
	}
}

static int parse_absorption(ac_t *ac, js_t *j)
{
	int applied[5] = { 0, 0, 0, 0, 0 };   /* role 1..4 の採用済みフラグ */
	if (jexpect(j, '[')) return 1;
	if (jpeek(j) == ']') { j->s++; return 0; }
	for (;;) {
		row_t row;
		if (parse_row(j, &row)) return 1;
		if (row.enabled && row.role >= 1 && row.role <= 4 && !applied[row.role]) {
			int walls[2], nw, w, b;
			double a[AC_NBAND_OFDX];
			/* 足りないバンドは最後の値で外挿 (幾何音響側と同じ規則)。
			 * 実効値 (境界に使う 1 値) は fmax が決まる ac_setup で選ぶ。 */
			for (b = 0; b < AC_NBAND_OFDX; b++)
				a[b] = (row.acount <= 0)   ? AC_ALPHA_DEFAULT
				     : (b < row.acount)    ? row.a[b]
				                           : row.a[row.acount - 1];
			nw = role_walls(row.role, walls);
			for (w = 0; w < nw; w++)
				for (b = 0; b < AC_NBAND_OFDX; b++)
					ac->alpha_bands[walls[w]][b] = a[b];
			applied[row.role] = 1;
			ac_log(ac, ".ofdx: absorption role %d -> alpha = "
			       "[%.4g %.4g %.4g %.4g %.4g %.4g] (125 Hz .. 4 kHz)",
			       row.role, a[0], a[1], a[2], a[3], a[4], a[5]);
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, ']');
	}
}

/* ── receivers 1 行 → 同じ位置の受音点へ名前を配る ───────────────
 *
 * GUI (OpenFDTD-X) の受音点リスト .ofdx acoustic.receivers[] は名前を持つが、
 * ソルバーが記録するのは .ofd の point 行である。両者は「マイクを 3D シーンへ
 * 配置すると point と receivers の両方に同じ座標の行が入る」という GUI の
 * 仕様で対応するので、**座標一致** (許容 = メッシュ最小刻み dxmin) で名前を
 * 引き当てる。名前が付くと出力が rir_<受音点名>.wav になり、GUI の
 * 「フォルダから自動割当」(rir_<受音点名>.wav) と噛み合う。
 * 一致しない行・無効行・既に名前のある受音点は素通り (前方互換)。 */
static void assign_recv_name(ac_t *ac, double x, double y, double z,
                             const char *name)
{
	double tol = (ac->dxmin > 0.0) ? ac->dxmin : 1e-6;
	double best = -1.0;
	int bi = -1, i;

	if (name[0] == '\0') return;
	for (i = 0; i < ac->nrecv; i++) {
		double dx = ac->recv[i].x - x;
		double dy = ac->recv[i].y - y;
		double dz = ac->recv[i].z - z;
		double d2 = dx * dx + dy * dy + dz * dz;
		if (ac->recv[i].name[0] != '\0') continue;   /* .ofd の名前を優先 */
		if (d2 > tol * tol) continue;
		if (bi < 0 || d2 < best) { best = d2; bi = i; }
	}
	if (bi < 0) return;
	snprintf(ac->recv[bi].name, sizeof(ac->recv[bi].name), "%s", name);
	ac_log(ac, ".ofdx: receiver #%d (%g %g %g) -> name \"%s\"",
	       bi + 1, ac->recv[bi].x, ac->recv[bi].y, ac->recv[bi].z, name);
}

static int parse_receiver_row(ac_t *ac, js_t *j)
{
	char key[64];
	char name[AC_NAME_MAX];
	double x = 0.0, y = 0.0, z = 0.0, v;
	int enabled = 1;                    /* 欠落キーは既定値 (旧ファイル互換) */

	name[0] = '\0';
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') { j->s++; return 0; }
	for (;;) {
		if (jstring(j, key, sizeof(key))) return 1;
		if (jexpect(j, ':')) return 1;
		if (!strcmp(key, "enabled")) {
			if (jbool(j, &enabled)) return 1;
		}
		else if (!strcmp(key, "x")) { if (jnumber(j, &v)) return 1; x = v; }
		else if (!strcmp(key, "y")) { if (jnumber(j, &v)) return 1; y = v; }
		else if (!strcmp(key, "z")) { if (jnumber(j, &v)) return 1; z = v; }
		else if (!strcmp(key, "name")) {
			if (jstring(j, name, sizeof(name))) return 1;
		}
		else {
			if (jskip(j)) return 1;   /* type / rir_file / 未知キー */
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		if (jexpect(j, '}')) return 1;
		if (enabled) assign_recv_name(ac, x, y, z, name);
		return 0;
	}
}

static int parse_receivers(ac_t *ac, js_t *j)
{
	if (jexpect(j, '[')) return 1;
	if (jpeek(j) == ']') { j->s++; return 0; }
	for (;;) {
		if (parse_receiver_row(ac, j)) return 1;
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, ']');
	}
}

/* acoustic.feeds[].directivity の値 -> バンド別の a[6] (D = a + (1-a) cos)。
 * 名前 (omni / subcardioid / cardioid / supercardioid / hypercardioid /
 * figure8)、数値 a (0..1)、またはバンド別の配列 (125 Hz .. 4 kHz、足りない
 * バンドは最後の値で外挿)。範囲外・未知の名前は既定値に落とさず非零終了
 * (数値を捏造しない)。幾何音響側 (ga_ofdx.c) と同じ規則。 */
static int parse_directivity(ac_t *ac, js_t *j, int idx, double a[AC_NBAND_OFDX])
{
	int b, n = 0;
	double v;
	if (jpeek(j) == '"') {
		char name[32];
		if (jstring(j, name, sizeof(name))) return 1;
		if (!strcmp(name, "omni")) v = 1.0;
		else if (!strcmp(name, "subcardioid")) v = AC_DIR_SUBCARDIOID;
		else if (!strcmp(name, "cardioid")) v = AC_DIR_CARDIOID;
		else if (!strcmp(name, "supercardioid")) v = AC_DIR_SUPERCARDIOID;
		else if (!strcmp(name, "hypercardioid")) v = AC_DIR_HYPERCARDIOID;
		else if (!strcmp(name, "figure8")) v = 0.0;
		else {
			ac_err(ac, ".ofdx acoustic.feeds[%d].directivity = \"%s\" is not a "
			       "known pattern (omni, subcardioid, cardioid, supercardioid, "
			       "hypercardioid, figure8 — or a number 0..1 = a in "
			       "D = a + (1-a) cos)", idx + 1, name);
			return 1;
		}
		for (b = 0; b < AC_NBAND_OFDX; b++) a[b] = v;
		return 0;
	}
	if (jpeek(j) == '[') {
		j->s++;
		if (jpeek(j) == ']') {
			ac_err(ac, ".ofdx acoustic.feeds[%d].directivity is an empty array",
			       idx + 1);
			return 1;
		}
		for (;;) {
			if (jnumber(j, &v)) return 1;
			if (!(v >= 0.0 && v <= 1.0)) {
				ac_err(ac, ".ofdx acoustic.feeds[%d].directivity[%d] = %g is out "
				       "of range (0 .. 1 = a in D = a + (1-a) cos)", idx + 1,
				       n + 1, v);
				return 1;
			}
			if (n < AC_NBAND_OFDX) a[n] = v;
			n++;
			if (jpeek(j) == ',') { j->s++; continue; }
			break;
		}
		if (jexpect(j, ']')) return 1;
		for (b = (n < AC_NBAND_OFDX ? n : AC_NBAND_OFDX); b < AC_NBAND_OFDX; b++)
			a[b] = a[(n < AC_NBAND_OFDX ? n : AC_NBAND_OFDX) - 1];
		return 0;
	}
	if (jnumber(j, &v)) return 1;
	if (!(v >= 0.0 && v <= 1.0)) {
		ac_err(ac, ".ofdx acoustic.feeds[%d].directivity = %g is out of range "
		       "(0 .. 1 = a in D = a + (1-a) cos)", idx + 1, v);
		return 1;
	}
	for (b = 0; b < AC_NBAND_OFDX; b++) a[b] = v;
	return 0;
}

/* ── acoustic.feeds : feed ごとのゲイン・遅延 (ADR-0010 Decision 7) ──
 * [ { gain, delay_s }, ... ] — 並びは .ofd の feed 行の順 (entry #1 =
 * feed #1)。行・キーの省略は既定値 gain = 1 / delay_s = 0 (従来動作)。
 * feed 数を超える行は warning + 無視。範囲外 (|gain| > 1000、delay_s < 0
 * または > 1 s) は既定値に落とさず非零終了する (数値を捏造しない)。
 * 幾何音響側 (ga_ofdx.c) と対称に実装する。
 *
 * キー名の注意 : acoustic.sources は**使えない**。GUI (OpenFDTD-X) が
 * そのキーを音源一覧 (AcousticSourceTab の配置表) として既に書いており、
 * 意味も並びも別物だから。詳細は ga_ofdx.c の同じ関数のコメント参照。 */
static int parse_feeds(ac_t *ac, js_t *j)
{
	int idx = 0, warned = 0, b;
	if (!ac->srcgain) {
		ac->srcgain  = (double *)malloc((size_t)(ac->nfeed > 0 ? ac->nfeed : 1)
		                                * sizeof(double));
		ac->srcdelay = (double *)calloc((size_t)(ac->nfeed > 0 ? ac->nfeed : 1),
		                                sizeof(double));
		if (!ac->srcgain || !ac->srcdelay) {
			ac_err(ac, "out of memory (acoustic.feeds, %d entries)", ac->nfeed);
			return 1;
		}
		for (b = 0; b < ac->nfeed; b++) ac->srcgain[b] = 1.0;
	}
	if (jexpect(j, '[')) return 1;
	if (jpeek(j) == ']') { j->s++; return 0; }
	for (;;) {
		char key[64];
		double gain = 1.0, delay = 0.0, v;
		double dir[AC_NBAND_OFDX], aim[3] = { 0.0, 0.0, 0.0 };
		int has_dir = 0, has_aim = 0;
		for (b = 0; b < AC_NBAND_OFDX; b++) dir[b] = 1.0;
		if (jexpect(j, '{')) return 1;
		if (jpeek(j) == '}') { j->s++; }
		else {
			for (;;) {
				if (jstring(j, key, sizeof(key))) return 1;
				if (jexpect(j, ':')) return 1;
				if (!strcmp(key, "gain")) {
					if (jnumber(j, &v)) return 1;
					if (!(v >= -AC_GAIN_MAX && v <= AC_GAIN_MAX)) {
						ac_err(ac, ".ofdx acoustic.feeds[%d].gain = %g is out "
						       "of range (|gain| <= %g; negative = polarity "
						       "inversion)", idx + 1, v, AC_GAIN_MAX);
						return 1;
					}
					gain = v;
				}
				else if (!strcmp(key, "delay_s")) {
					if (jnumber(j, &v)) return 1;
					if (!(v >= 0.0 && v <= AC_DELAY_MAX)) {
						ac_err(ac, ".ofdx acoustic.feeds[%d].delay_s = %g is "
						       "out of range (0 .. %g s; t = 0 is the common "
						       "time origin — delays cannot be negative)",
						       idx + 1, v, AC_DELAY_MAX);
						return 1;
					}
					delay = v;
				}
				else if (!strcmp(key, "directivity")) {
					if (parse_directivity(ac, j, idx, dir)) return 1;
					has_dir = 1;
				}
				else if (!strcmp(key, "aim")) {
					int c = 0;
					if (jexpect(j, '[')) return 1;
					for (;;) {
						if (jnumber(j, &v)) return 1;
						if (c < 3) aim[c] = v;
						c++;
						if (jpeek(j) == ',') { j->s++; continue; }
						break;
					}
					if (jexpect(j, ']')) return 1;
					if (c != 3) {
						ac_err(ac, ".ofdx acoustic.feeds[%d].aim must be a "
						       "3-vector [x, y, z] (got %d values)", idx + 1, c);
						return 1;
					}
					has_aim = 1;
				}
				else {
					if (jskip(j)) return 1;   /* 未知キー (前方互換) */
				}
				if (jpeek(j) == ',') { j->s++; continue; }
				if (jexpect(j, '}')) return 1;
				break;
			}
		}
		if (idx < ac->nfeed) {
			ac->srcgain[idx]  = gain;
			ac->srcdelay[idx] = delay;
			ac_log(ac, ".ofdx: feed #%d -> gain = %.4g, delay = %.4g s",
			       idx + 1, gain, delay);
			if (has_dir || has_aim) {
				if (!ac->srcdir_bands) {
					size_t nf = (size_t)ac->nfeed;
					ac->srcdir_bands = (double *)malloc(nf * AC_NBAND_OFDX
					                                    * sizeof(double));
					ac->srcaim = (double *)calloc(nf * 3, sizeof(double));
					if (!ac->srcdir_bands || !ac->srcaim) {
						ac_err(ac, "out of memory (acoustic.feeds directivity)");
						return 1;
					}
					for (b = 0; b < ac->nfeed * AC_NBAND_OFDX; b++)
						ac->srcdir_bands[b] = 1.0;
				}
				for (b = 0; b < AC_NBAND_OFDX; b++)
					ac->srcdir_bands[(size_t)idx * AC_NBAND_OFDX + b] = dir[b];
				for (b = 0; b < 3; b++) ac->srcaim[3 * idx + b] = aim[b];
				ac_log(ac, ".ofdx: feed #%d -> directivity a = [%.4g %.4g %.4g "
				       "%.4g %.4g %.4g] (D = a + (1-a) cos, 125 Hz .. 4 kHz), "
				       "aim = %s(%.4g, %.4g, %.4g)", idx + 1, dir[0], dir[1],
				       dir[2], dir[3], dir[4], dir[5], has_aim ? "" : "unset ",
				       aim[0], aim[1], aim[2]);
			}
		}
		else if (!warned) {
			ac_log(ac, "warning: .ofdx acoustic.feeds has more entries than "
			       "the .ofd has feeds (%d) — extra entries ignored", ac->nfeed);
			warned = 1;
		}
		idx++;
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, ']');
	}
}

/* ── acoustic.obstacles : 障害物 (geometry) ごとの材質 ───────────────
 * [ { "geometry": 1 起点の番号, "alpha": [6 値], "enabled", "name",
 *     "scattering" (幾何音響専用 — ここでは読み飛ばす) }, ... ]
 * acoustic 直下に置くのは幾何音響と**共有する**キーだから (両ソルバーが
 * 同じ障害物を同じ材質で見る)。幾何音響専用の acoustic.ga.obstacles[] は
 * 読まない (acoustic.ga は丸ごと読み飛ばす規約 — そちらだけを書いた既存の
 * 入力で FDTD の結果が変わらないように)。alpha 省略は剛体のまま、足りない
 * バンドは最後の値で外挿 (外壁と同じ規則)。存在しない番号は非零終了、
 * 同じ番号の行が複数あれば最初の行を使う (幾何音響側と同じ規則)。 */
static int parse_obstacle_row(ac_t *ac, js_t *j)
{
	char key[64];
	double a[AC_NBAND_OFDX], v;
	int acount = 0, idx = 0, enabled = 1, b;

	for (b = 0; b < AC_NBAND_OFDX; b++) a[b] = 0.0;
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') { j->s++; return 0; }
	for (;;) {
		if (jstring(j, key, sizeof(key))) return 1;
		if (jexpect(j, ':')) return 1;
		if (!strcmp(key, "enabled")) {
			if (jbool(j, &enabled)) return 1;
		}
		else if (!strcmp(key, "geometry")) {
			if (jnumber(j, &v)) return 1;
			idx = (int)v;
		}
		else if (!strcmp(key, "alpha")) {
			if (jexpect(j, '[')) return 1;
			if (jpeek(j) == ']') { j->s++; }
			else {
				for (;;) {
					if (jnumber(j, &v)) return 1;
					if (v < 0.0) v = 0.0;
					if (v > 1.0) v = 1.0;
					if (acount < AC_NBAND_OFDX) a[acount] = v;
					acount++;
					if (jpeek(j) == ',') { j->s++; continue; }
					break;
				}
				if (jexpect(j, ']')) return 1;
			}
		}
		else {
			if (jskip(j)) return 1;   /* name / scattering / 未知キー */
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		if (jexpect(j, '}')) return 1;
		break;
	}
	if (!enabled) return 0;
	if (idx < 1 || idx > ac->ngeom) {
		ac_err(ac, ".ofdx acoustic.obstacles: geometry = %d does not match "
		       "any geometry line in the .ofd (it has %d — the index is "
		       "1-based, same as \"geometry #N\" in solver.log)", idx, ac->ngeom);
		return 1;
	}
	if (!ac->obs_has) {
		ac->obs_has = (unsigned char *)calloc((size_t)ac->ngeom, 1);
		ac->obs_bands = (double *)calloc((size_t)ac->ngeom * AC_NBAND_OFDX,
		                                 sizeof(double));
		if (!ac->obs_has || !ac->obs_bands) {
			ac_err(ac, "out of memory (acoustic.obstacles, %d geometries)",
			       ac->ngeom);
			return 1;
		}
	}
	if (ac->obs_has[idx - 1]) {
		ac_log(ac, "warning: .ofdx acoustic.obstacles has multiple rows for "
		       "geometry #%d — using the first", idx);
		return 0;
	}
	ac->obs_has[idx - 1] = 1;
	for (b = 0; b < AC_NBAND_OFDX; b++)
		ac->obs_bands[(size_t)(idx - 1) * AC_NBAND_OFDX + b] =
			(acount <= 0) ? 0.0 : (b < acount) ? a[b] : a[acount - 1];
	{
		const double *o = ac->obs_bands + (size_t)(idx - 1) * AC_NBAND_OFDX;
		ac_log(ac, ".ofdx: obstacle #%d material -> alpha = "
		       "[%.4g %.4g %.4g %.4g %.4g %.4g] (125 Hz .. 4 kHz, "
		       "acoustic.obstacles)", idx, o[0], o[1], o[2], o[3], o[4], o[5]);
	}
	return 0;
}

static int parse_obstacles(ac_t *ac, js_t *j)
{
	if (jexpect(j, '[')) return 1;
	if (jpeek(j) == ']') { j->s++; return 0; }
	for (;;) {
		if (parse_obstacle_row(ac, j)) return 1;
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, ']');
	}
}

/* ── acoustic.room.fill : 室の外を埋める障害物 (直方体でない室) ────────
 * "room": { "fill": [ { "geometry": 1 起点の番号, "role": 1..4 }, ... ] }
 * (契約は OpenFDTD-X の ADR-0017。acoustic 直下 — 幾何音響側も同じキーを
 * 読む)。role は吸音表の行 (1 天井 / 2 側壁 / 3 後壁 / 4 床) で、その壁の
 * 吸音率を埋め草の面に使う (acoustic.obstacles[] に同じ番号があればそちらが
 * 優先)。存在しない番号・範囲外の role は非零終了。 */
static int parse_fill_row(ac_t *ac, js_t *j)
{
	char key[64];
	double v;
	int idx = 0, role = 0, enabled = 1;
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') j->s++;
	else for (;;) {
		if (jstring(j, key, sizeof(key))) return 1;
		if (jexpect(j, ':')) return 1;
		if (!strcmp(key, "enabled")) {
			if (jbool(j, &enabled)) return 1;
		}
		else if (!strcmp(key, "geometry")) {
			if (jnumber(j, &v)) return 1;
			idx = (v == floor(v) && fabs(v) < 1e9) ? (int)v : 0;
		}
		else if (!strcmp(key, "role")) {
			if (jnumber(j, &v)) return 1;
			role = (v == 1.0 || v == 2.0 || v == 3.0 || v == 4.0) ? (int)v : -1;
		}
		else {
			if (jskip(j)) return 1;
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		if (jexpect(j, '}')) return 1;
		break;
	}
	if (!enabled) return 0;
	if (idx < 1 || idx > ac->ngeom) {
		ac_err(ac, ".ofdx acoustic.room.fill: geometry = %d does not match any "
		       "geometry line in the .ofd (it has %d — the index is 1-based, same "
		       "as \"geometry #N\" in solver.log)", idx, ac->ngeom);
		return 1;
	}
	if (role < 1) {
		ac_err(ac, ".ofdx acoustic.room.fill: geometry #%d needs \"role\": 1 "
		       "(ceiling), 2 (side wall), 3 (rear wall) or 4 (floor)", idx);
		return 1;
	}
	if (!ac->fill_role) {
		ac->fill_role = (unsigned char *)calloc((size_t)ac->ngeom, 1);
		if (!ac->fill_role) {
			ac_err(ac, "out of memory (acoustic.room.fill)");
			return 1;
		}
	}
	if (ac->fill_role[idx - 1]) {
		ac_log(ac, "warning: .ofdx acoustic.room.fill has multiple rows for "
		       "geometry #%d — using the first", idx);
		return 0;
	}
	ac->fill_role[idx - 1] = (unsigned char)role;
	ac->nfill++;
	return 0;
}

/* ── acoustic.room.mesh : 三角形メッシュの室 (ADR-0019) ────────────────
 * "mesh": { "vertices": [x, y, z, ...], "parts": [ { "name", "role", "smooth",
 *           "alpha", "scattering", "triangles": [i, j, k, ...] }, ... ] }
 * 頂点は .ofd と同じ座標 [m]、三角形は頂点の番号 (0 起点) 3 個ずつ。role は
 * 吸音表の行 (1 天井 / 2 側壁 / 3 後壁 / 4 床)、alpha を書けばその部位だけの
 * 吸音率。acoustic 直下なので幾何音響側も同じキーを読む (scattering は幾何音響
 * 専用、smooth は metadata に写すだけ)。形の点検は mesh.c。 */

/* 数の並びを読む (個数の上限 max) */
static int parse_numbers(ac_t *ac, js_t *j, int max, const char *what, double **out, int *n)
{
	double *a = NULL;
	int cap = 0;
	*out = NULL;
	*n = 0;
	if (jexpect(j, '[')) return 1;
	if (jpeek(j) == ']') { j->s++; return 0; }
	for (;;) {
		double v;
		if (jnumber(j, &v)) { free(a); return 1; }
		if (*n == cap) {
			double *q;
			if (cap >= max) {
				ac_err(ac, ".ofdx acoustic.room.mesh: too many %s (the limit is %d)",
				       what, max / 3);
				free(a);
				return 1;
			}
			cap = cap ? 2 * cap : 256;
			if (cap > max) cap = max;
			q = (double *)realloc(a, (size_t)cap * sizeof(double));
			if (!q) {
				ac_err(ac, "out of memory (.ofdx acoustic.room.mesh %s)", what);
				free(a);
				return 1;
			}
			a = q;
		}
		a[(*n)++] = v;
		if (jpeek(j) == ',') { j->s++; continue; }
		break;
	}
	if (jexpect(j, ']')) { free(a); return 1; }
	if (*n % 3 != 0) {
		ac_err(ac, ".ofdx acoustic.room.mesh: %d numbers in \"%s\" is not a multiple of 3",
		       *n, what);
		free(a);
		return 1;
	}
	*out = a;
	return 0;
}

static int parse_mesh_part(ac_t *ac, js_t *j)
{
	ac_mesh_t *m = ac->mesh;
	ac_mpart_t *q = (ac_mpart_t *)realloc(m->pt, (size_t)(m->np + 1) * sizeof(ac_mpart_t));
	char key[64];
	double v, *tri = NULL;
	int b, i, n = 0;
	row_t row;
	if (!q) {
		ac_err(ac, "out of memory (.ofdx acoustic.room.mesh parts)");
		return 1;
	}
	m->pt = q;
	q += m->np;
	memset(q, 0, sizeof(*q));
	row.acount = 0;
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') j->s++;
	else for (;;) {
		if (jstring(j, key, sizeof(key)) || jexpect(j, ':')) goto bad;
		if (!strcmp(key, "name")) {
			if (jstring(j, q->name, sizeof(q->name))) goto bad;
		}
		else if (!strcmp(key, "role")) {
			if (jnumber(j, &v)) goto bad;
			q->role = (v == 1.0 || v == 2.0 || v == 3.0 || v == 4.0) ? (int)v : 0;
		}
		else if (!strcmp(key, "smooth")) {
			if (jbool(j, &q->smooth)) goto bad;
		}
		else if (!strcmp(key, "alpha")) {
			row.acount = 0;
			if (parse_alpha_array(j, &row)) goto bad;
		}
		else if (!strcmp(key, "triangles")) {
			free(tri);
			if (parse_numbers(ac, j, 3 * AC_MESH_TRI_MAX, "triangles", &tri, &n)) return 1;
		}
		else if (jskip(j)) goto bad;           /* scattering / 未知キー */
		if (jpeek(j) == ',') { j->s++; continue; }
		if (jexpect(j, '}')) goto bad;
		break;
	}
	if (q->role == 0) {
		ac_err(ac, ".ofdx acoustic.room.mesh: parts[%d]%s%s needs \"role\": 1 (ceiling), "
		       "2 (side wall), 3 (rear wall) or 4 (floor)", m->np, q->name[0] ? " " : "",
		       q->name);
		goto bad;
	}
	if (m->nt + n / 3 > AC_MESH_TRI_MAX) {
		ac_err(ac, ".ofdx acoustic.room.mesh: too many triangles (the limit is %d)",
		       AC_MESH_TRI_MAX);
		goto bad;
	}
	if (row.acount > 0) {
		if (row.acount > AC_NBAND_OFDX) row.acount = AC_NBAND_OFDX;
		q->has_alpha = 1;
		for (b = 0; b < AC_NBAND_OFDX; b++)
			q->bands[b] = row.a[(b < row.acount) ? b : row.acount - 1];
	}
	q->t0 = m->nt;
	q->nt = n / 3;
	if (n > 0) {
		int *t = (int *)realloc(m->t, (size_t)(3 * m->nt + n) * sizeof(int));
		int *p = t ? (int *)realloc(m->part, (size_t)(m->nt + n / 3) * sizeof(int)) : NULL;
		if (t) m->t = t;
		if (p) m->part = p;
		if (!t || !p) {
			ac_err(ac, "out of memory (.ofdx acoustic.room.mesh triangles)");
			goto bad;
		}
		for (i = 0; i < n; i++) {
			if (tri[i] != floor(tri[i]) || fabs(tri[i]) > 1e9) {
				ac_err(ac, ".ofdx acoustic.room.mesh: parts[%d] has a vertex number "
				       "that is not an integer (%g)", m->np, tri[i]);
				goto bad;
			}
			t[3 * m->nt + i] = (int)tri[i];
		}
		for (i = 0; i < n / 3; i++) p[m->nt + i] = m->np;
		m->nt += n / 3;
	}
	m->np++;
	free(tri);
	return 0;
bad:
	free(tri);
	return 1;
}

static int parse_mesh(ac_t *ac, js_t *j)
{
	char key[64];
	int n;
	if (ac->mesh) {
		ac_err(ac, ".ofdx acoustic.room.mesh is given twice");
		return 1;
	}
	ac->mesh = (ac_mesh_t *)calloc(1, sizeof(ac_mesh_t));
	if (!ac->mesh) {
		ac_err(ac, "out of memory (.ofdx acoustic.room.mesh)");
		return 1;
	}
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') { j->s++; return 0; }
	for (;;) {
		if (jstring(j, key, sizeof(key)) || jexpect(j, ':')) return 1;
		if (!strcmp(key, "vertices")) {
			free(ac->mesh->v);
			ac->mesh->v = NULL;
			if (parse_numbers(ac, j, 3 * AC_MESH_VERT_MAX, "vertices", &ac->mesh->v, &n))
				return 1;
			ac->mesh->nv = n / 3;
		}
		else if (!strcmp(key, "parts")) {
			if (jexpect(j, '[')) return 1;
			if (jpeek(j) == ']') j->s++;
			else for (;;) {
				if (parse_mesh_part(ac, j)) return 1;
				if (jpeek(j) == ',') { j->s++; continue; }
				if (jexpect(j, ']')) return 1;
				break;
			}
		}
		else if (jskip(j)) return 1;
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, '}');
	}
}

/* acoustic.room : 読むのは fill と mesh (他の子キーは読み飛ばす) */
static int parse_room(ac_t *ac, js_t *j)
{
	char key[64];
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') { j->s++; return 0; }
	for (;;) {
		if (jstring(j, key, sizeof(key))) return 1;
		if (jexpect(j, ':')) return 1;
		if (!strcmp(key, "fill")) {
			if (jexpect(j, '[')) return 1;
			if (jpeek(j) == ']') j->s++;
			else for (;;) {
				if (parse_fill_row(ac, j)) return 1;
				if (jpeek(j) == ',') { j->s++; continue; }
				if (jexpect(j, ']')) return 1;
				break;
			}
		}
		else if (!strcmp(key, "mesh") && jpeek(j) != 'n') {      /* null は無いのと同じ */
			if (parse_mesh(ac, j)) return 1;
		}
		else {
			if (jskip(j)) return 1;
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, '}');
	}
}

/* root.acoustic の中身 (読むのは absorption / receivers / multi_source /
 * feeds / angle_dependent_absorption / frequency_dependent_impedance /
 * obstacles / room のみ、他は読み飛ばす) */
static int walk_acoustic(ac_t *ac, js_t *j)
{
	char key[64];
	int bv;
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') { j->s++; return 0; }
	for (;;) {
		if (jstring(j, key, sizeof(key))) return 1;
		if (jexpect(j, ':')) return 1;
		if (!strcmp(key, "absorption")) {
			if (parse_absorption(ac, j)) return 1;
		}
		else if (!strcmp(key, "feeds")) {
			/* feed ごとのゲイン・遅延 (ADR-0010 Decision 7)。multi_source と
			 * 同じく acoustic 直下 — 幾何音響側も同じキーを読む (対称)。
			 * acoustic.sources は GUI の音源一覧が使っている別キー
			 * (未知キーとして読み飛ばす — parse_feeds のコメント参照)。 */
			if (parse_feeds(ac, j)) return 1;
		}
		else if (!strcmp(key, "receivers")) {
			if (parse_receivers(ac, j)) return 1;
		}
		else if (!strcmp(key, "room")) {
			/* 直方体でない室 (ADR-0017 / ADR-0019)。キーが無ければ従来どおり直方体 */
			if (parse_room(ac, j)) return 1;
		}
		else if (!strcmp(key, "obstacles")) {
			/* 障害物の材質 — 幾何音響と共有するキー (parse_obstacles 参照) */
			if (parse_obstacles(ac, j)) return 1;
		}
		else if (!strcmp(key, "angle_dependent_absorption")) {
			/* 角度依存吸音 (局所反応境界) : 既定 false = 従来どおり
			 * R = sqrt(1-alpha) (垂直入射解釈)。acoustic.ga ではなく
			 * acoustic 直下 — 幾何音響側も同じキーを読む (両ソルバーが
			 * 違う壁で計算するとクロスオーバーの整合が壊れるため)。 */
			if (jbool(j, &bv)) return 1;
			ac->angle_dep = bv;
		}
		else if (!strcmp(key, "frequency_dependent_impedance")) {
			/* 帯域内の周波数依存インピーダンス (FDTD だけ — 幾何音響は
			 * もともとバンド別)。既定 false = 有効帯域内のバンド平均の 1 値。 */
			if (jbool(j, &bv)) return 1;
			ac->fd_imp = bv;
		}
		else if (!strcmp(key, "multi_source")) {
			/* 複数音源の契約 (ADR-0010) : 既定 false = feed #1 のみ。
			 * 幾何音響側 (ofdx_acoustic_ga) も同じキーを読む — 両ソルバーが
			 * 同じ音源集合を使わないとハイブリッド合成が壊れるため。 */
			if (jbool(j, &bv)) return 1;
			ac->multi_source = bv;
		}
		else {
			if (jskip(j)) return 1;
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, '}');
	}
}

/* root オブジェクトを歩き、acoustic だけ処理して他は読み飛ばす */
static int walk_object(ac_t *ac, js_t *j, const char *target, int depth)
{
	char key[64];
	(void)depth;
	if (jexpect(j, '{')) return 1;
	if (jpeek(j) == '}') { j->s++; return 0; }
	for (;;) {
		if (jstring(j, key, sizeof(key))) return 1;
		if (jexpect(j, ':')) return 1;
		if (!strcmp(key, target)) {
			if (walk_acoustic(ac, j)) return 1;
		}
		else {
			if (jskip(j)) return 1;
		}
		if (jpeek(j) == ',') { j->s++; continue; }
		return jexpect(j, '}');
	}
}

int ac_read_ofdx(ac_t *ac)
{
	FILE *fp = ac_fopen(ac->ofdx_path, "rb");
	char *buf;
	long len;
	js_t j;
	int rc;

	if (!fp) {
		ac_log(ac, "no .ofdx sidecar (%s) — all walls use default alpha = %g",
		       ac->ofdx_path, AC_ALPHA_DEFAULT);
		return 0;
	}
	ac->have_ofdx = 1;
	if (fseek(fp, 0, SEEK_END) != 0 || (len = ftell(fp)) < 0 ||
	    fseek(fp, 0, SEEK_SET) != 0) {
		ac_err(ac, "cannot read .ofdx '%s'", ac->ofdx_path);
		fclose(fp);
		return 1;
	}
	buf = (char *)malloc((size_t)len + 1);
	if (!buf) {
		ac_err(ac, "out of memory (.ofdx, %ld bytes)", len);
		fclose(fp);
		return 1;
	}
	if (fread(buf, 1, (size_t)len, fp) != (size_t)len) {
		ac_err(ac, "cannot read .ofdx '%s'", ac->ofdx_path);
		free(buf);
		fclose(fp);
		return 1;
	}
	fclose(fp);
	buf[len] = '\0';

	j.s = buf;
	j.end = buf + len;
	/* UTF-8 BOM は読み飛ばす */
	if (len >= 3 && (unsigned char)buf[0] == 0xEF &&
	    (unsigned char)buf[1] == 0xBB && (unsigned char)buf[2] == 0xBF)
		j.s += 3;

	ac_log(ac, "reading .ofdx sidecar: %s", ac->ofdx_path);
	rc = walk_object(ac, &j, "acoustic", 0);
	free(buf);
	if (rc != 0) {
		/* 壊れた JSON・値域外の値で黙って既定値を使うのは「静かに狂う」ので
		 * 明確に失敗させる (値域外なら具体的な理由はこの直前に出ている —
		 * 文言は幾何音響側 ga_ofdx.c と揃える) */
		ac_err(ac, "malformed JSON or bad value in .ofdx '%s' (fix or remove "
		       "the sidecar)", ac->ofdx_path);
		return 1;
	}
	/* 実効値 (どのバンドを使うか) は fmax が決まる ac_setup で決めてログする */
	return 0;
}
