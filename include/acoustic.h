/* acoustic.h — ofdx_acoustic_fdtd 共有定義 (コンテキスト構造体と各段の入口)
 *
 * OpenFDTD-X の室内音響用外部 FDTD ソルバー (ADR-0007 の出力契約に準拠)。
 * OpenPEEC と同じ設計規約: グローバル変数禁止、状態は ac_t コンテキスト
 * 構造体 1 個を main で確保して各関数に渡す。C11、外部ライブラリ依存なし。
 */
#ifndef ACOUSTIC_H
#define ACOUSTIC_H

#include <stdio.h>

/* ── 識別情報 (metadata.json に出力) ────────────────────────────── */
#define AC_SOLVER_NAME       "ofdx_acoustic_fdtd"
#define AC_SOLVER_VERSION    "1.0.0"
#define AC_CONTRACT_VERSION  1

/* ── 物理定数 (20 ℃ 空気) ──────────────────────────────────────── */
#define AC_C0    343.0        /* 音速 [m/s] */
#define AC_RHO0  1.204        /* 密度 [kg/m^3] */

/* ── 数値仕様 (v1) ─────────────────────────────────────────────── */
#define AC_CFL           0.99        /* Courant 数の上限 (c·dt·sqrt(3)/dx <= 0.99) */
#define AC_MAX_CELLS     30000000    /* セル総数の上限 (超えたら非零終了) */
#define AC_ALPHA_DEFAULT 0.1        /* 吸音表が無い/該当 role が無い壁の吸音率 */
#define AC_NBAND_OFDX    6          /* .ofdx alpha[] のバンド数 (125 Hz .. 4 kHz) */
#define AC_BAND_F0       125.0      /* 最低バンドの中心周波数 [Hz] */
#define AC_TMIN          0.5        /* 計算時間 T = clamp(1.5 T_Sabine, 0.5, 3.0) [s] */
#define AC_TMAX          3.0
#define AC_SABINE_COEF   0.161      /* T_Sabine = 0.161 V/A */

/* 音源ごとのゲイン・遅延 (.ofdx acoustic.sources[] — ADR-0010 Decision 7)
 * の値域。範囲外は既定値に落とさず非零終了する (数値を捏造しない)。
 * 幾何音響側 (ga.h) と同じ値 — 両ソルバーで対称。 */
#define AC_GAIN_MAX   1000.0        /* |gain| の上限 (負は極性反転) */
#define AC_DELAY_MAX  1.0           /* delay_s の上限 [s] (下限は 0) */

/* 1 次指向性の名前 -> a (D = a + (1-a) cos)。幾何音響側 (ga.h) と同じ値 */
#define AC_DIR_SUBCARDIOID   0.7
#define AC_DIR_CARDIOID      0.5
#define AC_DIR_SUPERCARDIOID 0.36602540378443865   /* (sqrt(3)-1)/2 : 前後比最大 */
#define AC_DIR_HYPERCARDIOID 0.25                  /* 指向係数最大 */

#define AC_PATH_MAX  4096
#define AC_NAME_MAX  64
#define AC_PI        3.14159265358979323846
#define AC_SQRT2     1.41421356237309504880   /* オクターブバンドの端 (fc/√2, fc·√2) */

/* 外壁インデックス (alpha[] / 境界係数の並び) */
enum { AC_XM = 0, AC_XP, AC_YM, AC_YP, AC_ZM, AC_ZP, AC_NWALL };

/* ── 入力要素 ──────────────────────────────────────────────────── */

typedef struct {
	int    shape;      /* .ofd の shape (1/2/11-13/31-33/41-43/51-53 を厳密に扱う) */
	double g[8];       /* shape パラメータ (本家 sol/ingeometry.c と同一) */
} ac_geom_t;

/* 帯域内の周波数依存インピーダンス (.ofdx acoustic.frequency_dependent_impedance、
 * opt-in)。規格化インピーダンス zeta(omega) = r + i omega m (質量型) または
 * r + k/(i omega) (剛性型) を、有効帯域内の最低・最高バンドの中心で
 * |R| = sqrt(1-alpha_b) に厳密に合わせる (導出は fdtd.c の fd_fit と
 * data/sample/tube_fd.ofd)。model = 0 は周波数非依存 (従来の式そのもの)。 */
typedef struct {
	int    model;      /* 0 = 周波数非依存, 1 = 質量型, 2 = 剛性型 */
	int    status;     /* 0 = 使わない (off/同値/1 バンド/剛体), 1 = フィット済み,
	                    * 2 = 実現不能 (warning — 従来の平均に戻す), 3 = 角度依存と併用 */
	double r;          /* 抵抗分 (規格化) */
	double m;          /* 質量 [s] (Z の i omega rho c m 項) */
	double k;          /* 剛性 [1/s] (Z の rho c k/(i omega) 項) */
} ac_fdfit_t;

/* 形状ごとのボクセル化結果 (setup で決定。solver.log と metadata.json に出す)。
 * 実際に剛体になった領域を数字で示す — 形状定義の誤り (軸の取り違え等) は
 * 体積・重心・外接範囲の解析値とのずれとして検証 (v) で見える。 */
typedef struct {
	long   ncell;      /* この形状が剛体にしたセル数 (他形状との重なりも数える) */
	double cen[3];     /* そのセル中心の平均 [m] (ncell = 0 なら 0) */
	double lo[3], hi[3]; /* そのセル群の外接範囲 (セル面) [m] */
	/* 表面の境界 (.ofdx acoustic.obstacles[]。指定なしは剛体 = 0) */
	double alpha;      /* 実効吸音率 (外壁と同じく有効帯域内のバンド平均) */
	double zeta;       /* 規格化インピーダンス Z/(rho c) (剛体は 0) */
	long   nface;      /* インピーダンス更新する流体との界面の数 */
	ac_fdfit_t fd;     /* 周波数依存インピーダンスのフィット (外壁と同じ規則) */
} ac_gvox_t;

/* 吸音性の障害物と流体の界面 1 枚 (外壁と同じ半陰的インピーダンス更新)。
 * sgn < 0 : 剛体が面の負側 (外壁 x- と同じ式 v = A v - B p)、
 * sgn > 0 : 剛体が正側 (外壁 x+ と同じ式 v = A v + B p)。 */
typedef struct {
	size_t vi;         /* 面の速度の添字 (axis の vx/vy/vz 内) */
	size_t pi;         /* 流体側セルの p の添字 */
	double A, B;       /* 境界係数 (外壁の wA / wB と同じ定義) */
	double C;          /* 剛性型の状態の係数 (外壁の wC と同じ定義。0 = 状態なし) */
	double psi;        /* 剛性型の状態 = 面の変位 int v dt (外壁の wpsi と同じ) */
	int    axis;       /* 0 = x, 1 = y, 2 = z */
	int    sgn;
} ac_oface_t;

/* ── 三角形メッシュの室 (.ofdx acoustic.room.mesh — OpenFDTD-X の ADR-0019、mesh.c) ──
 * あれば、室の境界は .ofd のメッシュ範囲の直方体ではなくこのメッシュになる。
 * 三角形の頂点は、読んだあと室の側から見て反時計回りにそろえる (法線 n は室の側) */
#define AC_MESH_TRI_MAX   200000   /* 三角形の数の上限 */
#define AC_MESH_VERT_MAX  600000   /* 頂点の数の上限 */

typedef struct {                   /* 部位 : 材質と role を共有する三角形の組 */
	char   name[AC_NAME_MAX];
	int    role;                   /* 1 天井 / 2 側壁 / 3 後壁 / 4 床 (吸音表の行) */
	int    smooth;                 /* 曲面の印 (幾何音響だけが使う。ここでは表示だけ) */
	int    t0, nt;                 /* 三角形の先頭と数 */
	int    has_alpha;              /* 0 = role の行の吸音率を使う */
	double bands[AC_NBAND_OFDX];   /* バンド別吸音率 */
	double area;                   /* [m^2] (メッシュから厳密) */
	double alpha;                  /* 実効吸音率 (外壁と同じく有効帯域内のバンド平均) */
	double zeta;                   /* 規格化インピーダンス (剛は 0) */
	long   nface;                  /* インピーダンス更新する格子面の数 */
	ac_fdfit_t fd;                 /* 周波数依存インピーダンスのフィット */
} ac_mpart_t;

typedef struct {                   /* セルの中心を通る格子線と三角形の交点 */
	double x;                      /* 線に沿った座標 [m] */
	int    tri;
	int    dir;                    /* +1 = 線の向きに進むと室へ入る、-1 = 出る */
} ac_mcross_t;

typedef struct {
	int         nv, nt, np;
	double     *v;                 /* 頂点 (3 * nv) [m] */
	int        *t;                 /* 三角形の頂点の番号 (3 * nt) */
	int        *part;              /* 三角形 -> 部位 */
	ac_mpart_t *pt;
	double     *n;                 /* 法線 (3 * nt)。面積 0 の三角形は 0 */
	double      lo[3], hi[3];      /* 外接箱 */
	double      vol, stot;         /* 容積・表面積 (メッシュから厳密) */
	double      gvol;              /* 格子の上の容積 (中心が室の中にあるセル) */
	int        *ls[3];             /* 軸ごと : 線 l の交点 = cr[ls[l] .. ls[l+1]-1] */
	ac_mcross_t *cr[3];
	long        nthin;             /* 1 セルより薄い壁として閉じた格子面の数 */
} ac_mesh_t;

typedef struct {
	char   name[AC_NAME_MAX];   /* .ofd point 行の "# 名前" (空可) */
	char   file[AC_NAME_MAX + 16]; /* 出力 WAV ファイル名 (setup で決定) */
	/* 受音点 #1 用の別名 rir_<名前>.wav (契約の rir.wav に加えて出す。
	 * GUI の「フォルダから自動割当」は名前照合なので、#1 も名前付きの
	 * ファイルが無いと割り当てられない)。空なら出力しない。 */
	char   alias[AC_NAME_MAX + 16];
	double x, y, z;             /* 指定座標 [m] */
	int    ic, jc, kc;          /* スナップ後のセル (setup で決定) */
} ac_recv_t;

/* ── コンテキスト (唯一の状態。main で 1 個確保) ────────────────── */
typedef struct {
	/* パスとログ */
	char  workdir[AC_PATH_MAX];
	char  ofd_path[AC_PATH_MAX];
	char  ofd_name[AC_NAME_MAX * 4];  /* metadata 用のファイル名 */
	char  ofdx_path[AC_PATH_MAX + 8];
	FILE *logfp;                       /* solver.log (main が開閉) */

	/* .ofd 入力 */
	char       title[256];
	double     x0, x1, y0, y1, z0, z1; /* 計算領域 [m] */
	double     dxmin;                  /* メッシュ最小刻み [m] */
	int        nonuniform;             /* 非一様メッシュだったか (警告用) */
	ac_geom_t *geom;
	int        ngeom;
	ac_gvox_t *gvox;                   /* ngeom 要素 (setup で確保、ac_free で解放) */
	/* 障害物の材質 (.ofdx acoustic.obstacles[] — acoustic 直下で幾何音響と
	 * 共有するキー)。NULL = 指定なし = 全障害物が剛体 (従来動作)。
	 * 幾何音響専用の acoustic.ga.obstacles[] は読まない (acoustic.ga は
	 * 丸ごと読み飛ばす規約 — 既存入力の FDTD 結果を変えないため)。 */
	unsigned char *obs_has;            /* ngeom 要素 : 1 = 材質指定あり */
	double        *obs_bands;          /* ngeom * AC_NBAND_OFDX (125 Hz .. 4 kHz) */
	/* 直方体でない室 (.ofdx acoustic.room.fill[]) : ngeom 要素。0 = 普通の
	 * 障害物、1..4 = 室の外を埋める物で、吸音表の行 (天井 / 側壁 / 後壁 / 床) の
	 * 材質を使う。NULL = 指定なし = 直方体の室 (従来動作)。 */
	unsigned char *fill_role;
	int            nfill;
	double         room_vol, room_area;  /* 埋め草を除いた室 (nfill > 0 のとき) */
	ac_mesh_t     *mesh;               /* 三角形メッシュの室 (NULL = 使わない) */
	ac_oface_t    *oface;              /* 吸音性の障害物の界面 (setup で作成) */
	long           noface;
	double     srcx, srcy, srcz;       /* feed #1 の位置 (metadata の source 用) */
	double    *feedpos;                /* 全 feed の座標 (3 * nfeed) */
	int        nfeed;
	ac_recv_t *recv;
	int        nrecv;
	double    *freq1;                  /* frequency1 (記録のみ、物理には不使用) */
	int        nfreq1;

	/* .ofdx (吸音率、壁ごと) */
	int    have_ofdx;
	/* バンド別吸音率 (125 Hz .. 4 kHz)。読んだ値をそのまま保持する。 */
	double alpha_bands[AC_NWALL][AC_NBAND_OFDX];
	/* 実効吸音率 (境界インピーダンスに使う 1 値)。ac_setup が
	 * **有効帯域 [0, fmax] と重なるオクターブバンドだけ**を平均して決める
	 * (fmax = c/(10 dx) は格子で決まる上限)。低域担当のソルバーが 4 kHz の
	 * 吸音率まで混ぜて壁を決めるのは誤りで、幾何音響側 (バンド別に使う) との
	 * クロスオーバー整合も崩れるため。重なるバンドが無い (fmax < 88.4 Hz) 場合は
	 * 最低バンド 125 Hz の値を使う。 */
	double alpha[AC_NWALL];
	int    alpha_nband;                /* 実効値に使ったバンド数 */
	double alpha_band_hi;              /* 使ったバンドの上端 [Hz] (ログ/metadata) */
	/* 複数音源 (契約は OpenFDTD-X の ADR-0010) : .ofdx acoustic.multi_source
	 * (既定 false = feed #1 のみ = 従来動作)。true で全 feed に同一の
	 * ガウシアン微分パルスを注入し (共通 t0)、rir.wav は重ね合わせになる。
	 * 幾何音響側 (ofdx_acoustic_ga) と**対称に**実装する — ハイブリッド合成
	 * (ADR-0008) のバンドエネルギー整合は両ソルバーが同じ音源集合を使う前提。 */
	int    multi_source;
	/* 角度依存吸音 (opt-in、既定 false = 従来どおり R = sqrt(1-alpha))。
	 * .ofdx の `acoustic.angle_dependent_absorption` — multi_source と同じく
	 * `acoustic` 直下で、幾何音響側 (ofdx_acoustic_ga) も同じキーを読む
	 * (`acoustic.ga` 側の同名キーがあればそちらが優先)。true では吸音表の
	 * **ランダム入射** alpha から Paris の式を逆に解いて規格化インピーダンス
	 * zeta を決め、境界を Z = rho c zeta にする。FDTD の局所反応境界は
	 * 角度依存性を離散化から自動的に持つので、決めるのは zeta だけ。
	 * 表の値を垂直入射として使う既定動作は斜入射で吸音が二重に効く。 */
	int    angle_dep;
	/* 帯域内の周波数依存インピーダンス (opt-in、既定 false = 従来どおり
	 * 有効帯域内のバンド平均の 1 値)。.ofdx の
	 * `acoustic.frequency_dependent_impedance`。幾何音響はもともとバンド別
	 * なので読まない (FDTD だけのキー — acoustic 直下に置くのは .ofdx を
	 * 共有するため)。ac_fdfit_t のコメント参照。 */
	int    fd_imp;

	/* 格子と時間 */
	double dx;
	int    nx, ny, nz;
	int    fs;            /* サンプリング周波数 [Hz] (= 1/dt, CFL を満たす最小整数) */
	double dt;
	int    nsteps;
	double duration;      /* = nsteps * dt */
	double tsab;          /* Sabine 残響時間 (A=0 のとき -1) */
	double fmax;          /* 音源設計帯域 = c/(10 dx) */
	double sigma, t0;     /* ガウシアン微分パルスの幅と遅延 */
	int    isrc, jsrc, ksrc;           /* feed #1 のセル (metadata 用) */
	int    nsrc;                       /* 使用する音源数 (= multi ? nfeed : 1) */
	int   *srccell;                    /* 使用音源のセル (i,j,k の 3 * nsrc) */
	/* 音源ごとのゲイン・遅延 (ADR-0010 Decision 7) : .ofdx acoustic.sources[]。
	 * feed 順に nfeed 要素 (省略は gain = 1 / delay = 0 = 従来動作)。
	 * feed i には gain_i * s(t - delay_i) を注入する (s は共通パルス)。
	 * NULL のままなら全既定値 (setup が既定値で確保する)。 */
	double *srcgain;                   /* nfeed 要素 (既定 1) */
	double *srcdelay;                  /* nfeed 要素 [s] (既定 0) */
	/* 音源の指向性 (.ofdx acoustic.feeds[].directivity / aim — OpenFDTD-X
	 * ADR-0014)。1 次の指向性 D(theta) = a + (1-a) cos(theta) (theta は aim
	 * からの角度)、正面 (theta = 0) で D = 1 = 無指向と同じ振幅に規格化。
	 * NULL = 全 feed 無指向 (従来動作)。幾何音響側と同じキー・同じ意味。
	 * 実装は単極子 (圧力の注入 x a) + 力の双極子 (速度の注入 x (1-a)、向き aim)
	 * の重ね合わせ — 線形系なので遠方で D(theta) になる (近距離場の
	 * 1/(ikr) 項も点音源の厳密解どおり)。 */
	double *srcdir_bands;              /* nfeed * AC_NBAND_OFDX : バンド別の a (既定 1) */
	double *srcaim;                    /* nfeed * 3 : 向き (setup で正規化。0 = 未指定) */
	double *srca;                      /* nfeed : 実効 a (有効帯域内のバンド平均) */

	/* 境界係数 (半陰的局所インピーダンス更新 v+ = wA v- ± wB p) */
	int    wrigid[AC_NWALL];  /* 1 = 剛壁 (更新しない) */
	double wZ[AC_NWALL];      /* インピーダンス [Pa s/m] (剛壁は 0) */
	double wzeta[AC_NWALL];   /* 規格化インピーダンス Z/(rho c) (剛壁は 0) */
	double wA[AC_NWALL], wB[AC_NWALL];
	/* 周波数依存インピーダンス (fd_imp)。剛性型の壁だけ wC != 0 で、面ごとの
	 * 状態 wpsi (変位 int v dt、壁の面の並び) を持つ :
	 *   v+ = wA v- -/+ wB p - wC psi,  psi += dt (v+ + v-)/2 */
	ac_fdfit_t wfd[AC_NWALL];
	double wC[AC_NWALL];
	double *wpsi[AC_NWALL];

	/* 場 (フラット配列。VLA 禁止 — OpenPEEC portability.md) */
	double        *p;              /* nx*ny*nz (セル中心) */
	double        *vx;             /* (nx+1)*ny*nz (x 面) */
	double        *vy;             /* nx*(ny+1)*nz (y 面) */
	double        *vz;             /* nx*ny*(nz+1) (z 面) */
	unsigned char *solid;          /* nx*ny*nz : 1 = 剛体セル */
	unsigned char *mvx, *mvy, *mvz; /* 面マスク : 1 = 更新する (両側とも流体) */

	/* 受音点の記録 (nrecv * nsteps) */
	double *rec;
} ac_t;

/* ── 各段の入口 ────────────────────────────────────────────────── */

/* main.c : ログ (solver.log とエラー時は stderr へ) */
void ac_log(ac_t *ac, const char *fmt, ...);
void ac_err(ac_t *ac, const char *fmt, ...);

/* UTF-8 パスで開く fopen。Windows の fopen は ANSI コードページ解釈なので
 * 日本語を含むパス・ファイル名 (GUI の受音点名は既定で「マイク N」) が
 * 開けない。Windows だけ UTF-16 へ変換して _wfopen を使う。
 * 他 OS は fopen そのまま。 */
FILE *ac_fopen(const char *path, const char *mode);

/* input_ofd.c */
int ac_find_input(ac_t *ac);              /* workdir から唯一の .ofd を探す */
int ac_read_ofd(ac_t *ac);

/* input_ofdx.c */
int ac_read_ofdx(ac_t *ac);               /* 無ければ既定値のまま 0 を返す */

/* fdtd.c */
int  ac_setup(ac_t *ac);
int  ac_run(ac_t *ac);                    /* stdout に "progress a/b" を出す */
void ac_free(ac_t *ac);

/* mesh.c : 三角形メッシュの室 (1 = 失敗、理由は ac_err 済み)
 *   ac_mesh_prepare  : 点検と、容積・表面積
 *   ac_mesh_voxelize : セルの中心が室の外なら out[] = 1
 *   ac_mesh_tri      : 軸 ax に垂直な格子面 (セル (i,j,k) の負の側) が表す三角形
 *   ac_mesh_close    : 1 セルより薄い壁の中の格子面を閉じる (面マスクを作った後)
 *   ac_mesh_inside   : 点が室の中か */
int  ac_mesh_prepare(ac_t *ac);
int  ac_mesh_voxelize(ac_t *ac, unsigned char *out);
int  ac_mesh_tri(const ac_t *ac, int ax, int i, int j, int k);
void ac_mesh_close(ac_t *ac);
int  ac_mesh_inside(const ac_mesh_t *m, const double p[3]);
void ac_mesh_free(ac_t *ac);

/* wav.c : float32 モノラル WAV (44 byte ヘッダ、WAVE_FORMAT_IEEE_FLOAT) */
int ac_write_wav_f32(const char *path, int fs, const double *x, int n);

/* jsonout.c */
int ac_write_metadata(ac_t *ac);
int ac_write_metrics(ac_t *ac);

#endif /* ACOUSTIC_H */
