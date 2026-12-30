#!/bin/sh
# acoustic_check.sh — ソルバー 2 本の検証 (CI 用、OpenPEEC peec_check.sh の流儀)
#
# data/sample/ の各ケースを実行し、rir.wav を解析解と比較する。
# 期待値の導出は各 .ofd ファイルのコメント参照 (すべて実装から独立な解析解)。
#
# ── ofdx_acoustic_fdtd (低域担当、FDTD) の判定 :
#  (a) 剛体閉箱 4x3x2.5 m の軸モード f_100/f_010/f_001 が ±3% (走査 DFT)
#  (b) 準 1D 管の端面反射 R = sqrt(1-alpha) が ±3% (alpha=0.3, 0.9)
#  (b3) 有効帯域外 (fmax より上) の alpha が RIR を変えない (バイト一致) —
#      実効吸音率は [0, fmax] と重なるオクターブバンドだけの平均
#  (i) 角度依存吸音 (opt-in) : Paris の逆解 zeta で境界を作り、垂直入射の
#      R = (zeta-1)/(zeta+1) が ±3%。false 指定は既定とビット一致、
#      alpha > 0.9512 はクランプ + warning
#  (o) 障害物の材質 (acoustic.obstacles) : 吸音性の障害物の面の R = sqrt(1-alpha)
#      ±3%、同じ位置の外壁と rir.wav がビット一致 (角度依存も)、キーなしは
#      剛体のまま、acoustic.ga.obstacles は読まない、不正な番号は非零終了
#  (p) 帯域内の周波数依存インピーダンス (opt-in) : 剛性型/質量型の端面の
#      |R(f)| (バンド中心の DFT) が 125/500 Hz で sqrt(1-alpha_b)、250 Hz で
#      1 次素子の閉形式 ±3%、metadata の k/m が閉形式 ±0.1%、false 指定・
#      帯域内同値は従来とビット一致、実現不能・角度依存との併用は warning +
#      従来とビット一致、障害物の面が外壁とビット一致
#  (c) 直接音到達 : |p| ピークが t = t0 + r/c ± (sigma + 2/fs)
#  (d) 剛壁のみ (alpha=0) でエネルギー保存 (1.4 s 窓 2 つの減衰 < 0.5 dB)
#  (v) 非直方体の geometry : 13 種の shape のボクセル体積が解析値と ±5%、
#      重心 ±dx/2、外接範囲 ±2dx。外接箱の内側・形状の外の受音点が通り、
#      形状の中の受音点は形状を名指しして拒否される
#  (e) 決定性 : 同一入力 2 回 / OMP_NUM_THREADS=1 と 4 で rir.wav ビット一致
#  (f) 契約 : 出力 4 ファイル、WAV ヘッダ、progress 行書式、異常系の非零終了
#  (h) 複数音源 (multi_source) : 2 feed の同時発火が各 feed 単独の和に一致
#      (離散更新の線形性、L2 相対 1e-5)
#  (h2) feed ごとのゲイン・遅延 (acoustic.feeds) : gain = 0.5 の RIR が
#      gain = 1 のビット等価な 0.5 倍 (2 の冪は丸めと可換)、delay = 5 ms で
#      ピークが 5 ms 移動、ゲイン・遅延つき重ね合わせの線形性、範囲外は非零終了
#
# ── ofdx_acoustic_ga (高域担当、幾何音響) の判定 :
#  (A) 自由音場 : 直接音の時刻 t = r/c と振幅 1/(4 pi r) が ±1%
#  (B) 剛体床 1 枚 : 直接音 + 1 次反射の 2 発が鏡像法の閉形式と ±1%
#  (C) 直方体箱 : バンド別 T60 (500 Hz / 4 kHz) が Eyring 式と ±5%
#  (D) 空気吸収 : 100 m・4 kHz の超過減衰が ISO 9613-2 Table 2 と ±0.5 dB
#  (E) 全 alpha=0 + 空気吸収 off : エコーグラムが減衰しない (< 0.5 dB)
#  (F) 決定性 : 再実行 / OMP_NUM_THREADS=1 と 4 で rir.wav ビット一致
#  (G) 契約 : 出力ファイル、WAV ヘッダ (48 kHz)、progress 行書式、
#      metadata の valid_band_hz、遮蔽・近似の warning、異常系の非零終了
#  (H) 剛体反射板の 1 次鏡面反射が閉形式と ±1% + 有限面からはみ出す像の棄却
#  (B2) 面ごとの散乱係数が室全体の既定を上書きする (床 s = 0 / 1)
#  (I) 局所反応境界の角度依存反射 R(theta) が Paris の式の逆解と ±1%
#  (J) 障害物の材質 (acoustic.ga.obstacles) : alpha で鏡面反射が
#      sqrt(1-alpha) 倍、scattering = 1 で鏡面像が消える、不正 index は非零終了、
#      acoustic 直下 (FDTD と共有) でも同じ板、両方あれば acoustic.ga が優先
#  (K) 複数音源 (multi_source) : 2 音源の直接音がそれぞれ 1/(4 pi r_i) ±1%、
#      既定は feed #1 のみ + warning (後方互換)、室外の音源は非零終了
#  (K2) feed ごとのゲイン・遅延 (acoustic.feeds) : 直接音がそれぞれ
#      gain_i/(4 pi r_i)・t = delay_i + r_i/c ±1%、範囲外は非零終了
#  (O) 1 次エッジ回折 (acoustic.ga.diffraction、opt-in) : 直方体 (90 度) と
#      三角柱 (60 度) の稜線の影の奥が Keller の GTD と ±2% (1/2/4 kHz)、
#      影の境界をまたいで全音場が連続 (±2%)、相反性、遮蔽、壁に接した稜線の
#      除外、false 指定 = 省略 (ビット一致)、床での鏡面反射を含む回折が
#      床で鏡映した全空間の計算と一致 (±0.5%)。2 次回折 (diffraction_order = 2) :
#      GTD の 2 重回折 ±4%、影の境界の連続性、床に立てた衝立 = 鏡映した全空間、
#      障害物の面での反射を含む
#      経路 = 床の計算 / 鏡像音源、別々の障害物の間 (平行・ねじれの GTD、
#      連続性、床の鏡映、反射板の端)、衝立の上端と同じ高さの音源・受音点、面の上に立つ壁の遮蔽、床を突き抜けた衝立
#  (Q) 直方体でない室 (acoustic.room.fill、両ソルバー) : 45 度回した直方体の室 =
#      軸に沿った室 (容積・表面積・有効帯域・早期反射 / FDTD のレベル ±1 dB)、
#      片流れ・切妻・扇形・L 字の容積と表面積が閉形式と一致、直方体で埋めた
#      室 = 小さい室 (FDTD はビット一致)、不正な指定は非零終了
#  (R) 三角形メッシュの室 (acoustic.room.mesh、両ソルバー) : 2 方向に傾けた直方体の
#      室 = 軸に沿った室 (容積・表面積・像の数・早期反射・幾何音響のレベル ±0.2 dB /
#      FDTD ±1.5 dB)、格子に載る直方体・L 字 = 同じ形の室 (FDTD はビット一致、幾何
#      音響は 2 次回折を含めて 1e-6)、床に台を彫った室 = 台を障害物で置いた室 (1e-6)、
#      室の稜線の回折 = GTD ±2%・連続性・相反性・同じ形の障害物 (傾けた室で 3 次まで ±1%)、
#      曲がった壁とドームの反射 = 曲面鏡の閉形式 ±5%、
#      円柱と球の共鳴 = ベッセル関数の閉形式 (周波数 ±2%、減衰 ±5%)、1 セルより薄い
#      壁が音を通さない、決定性、null = キーなし、warning、不正な指定は非零終了
#  (L) バンド別の散乱係数 (scattering の配列指定) : s_b = 0 のバンドの DFT が
#      閉形式 |A0 e^{-iwt0} + A1 e^{-iwt1}| と ±1% (そのバンドは鏡面が
#      減らず拡散も混ざらない)、3 つの指定経路 (absorption 行 / 室既定 /
#      obstacles 行)、範囲外は非零終了
#
# WAV の読みは od -t f4 (float32 リトルエンディアン)。CI の 3 OS
# (Linux / macOS / Windows Git Bash) はいずれもリトルエンディアンかつ
# coreutils/BSD od が -j/-t f4 に対応している。
#
# 使い方 :
#   acoustic_check.sh <ofdx_acoustic_fdtd(絶対パス)> [作業ディレクトリ] [<ofdx_acoustic_ga>]
# 第 3 引数を省略すると第 1 引数のファイル名の "fdtd" を "ga" に置き換えた
# パスを使う (.exe も含めて解決できる)。

set -e

SOLVER="$1"
WORK="${2:-.}"
SRC="$(cd "$(dirname "$0")" && pwd)"
PI=3.14159265358979

if [ -z "$SOLVER" ]; then
	echo "Usage: acoustic_check.sh <ofdx_acoustic_fdtd> [workdir] [ofdx_acoustic_ga]" >&2
	exit 2
fi

GA_SOLVER="${3:-}"
if [ -z "$GA_SOLVER" ]; then
	GA_SOLVER=$(printf '%s' "$SOLVER" | sed 's/ofdx_acoustic_fdtd/ofdx_acoustic_ga/')
fi

mkdir -p "$WORK"
status=0

# run_case <case名> <ファイル...> : 作業サブディレクトリに copy して実行。
# 入力ファイル名は渡さない (working_dir 直下の唯一の .ofd 自動探索も検証対象)
run_case() {
	_name="$1"; shift
	_dir="$WORK/$_name"
	rm -rf "$_dir"
	mkdir -p "$_dir"
	for _f in "$@"; do cp "$SRC/$_f" "$_dir/"; done
	if "$SOLVER" "$_dir" > "$_dir/stdout.log" 2> "$_dir/stderr.log"; then :; else
		echo "*** $_name: solver failed (see $_dir/stderr.log)" >&2
		status=1
		return 1
	fi
}

# chk <label> <actual> <expected> <tol(相対)>
chk() {
	awk -v a="$2" -v e="$3" -v tol="$4" -v lb="$1" 'BEGIN {
		d = (a - e) / e; ad = (d < 0) ? -d : d;
		printf "%-26s actual=%.6g expected=%.6g -> %s %+.4f%%\n", lb, a, e, (ad <= tol) ? "OK" : "NG", d * 100;
		exit (ad <= tol) ? 0 : 1
	}' || status=1
}

# chkabs <label> <actual> <expected> <tol(絶対)> <単位>
chkabs() {
	awk -v a="$2" -v e="$3" -v tol="$4" -v u="$5" -v lb="$1" 'BEGIN {
		d = a - e; ad = (d < 0) ? -d : d;
		printf "%-26s actual=%.6g expected=%.6g -> %s %+.4f %s\n", lb, a, e, (ad <= tol) ? "OK" : "NG", d, u;
		exit (ad <= tol) ? 0 : 1
	}' || status=1
}

# ok <label> <条件の真偽 (0=真)> : grep 等の結果をそのまま判定にする
say_ok() { printf "%-26s -> OK%s\n" "$1" "${2:-}"; }
say_ng() { printf "%-26s -> NG%s\n" "$1" "${2:-}" >&2; status=1; }

# paris_zeta <alpha_stat> : 局所反応境界の規格化インピーダンス zeta を
# Paris の式 alpha_stat = (8/z^2)[z + 1 - 2 ln(1+z) - 1/(1+z)] から二分法で
# 逆に解く (山 zeta = 1.5537 より右の枝 — 公表された閉形式の独立実装で、
# ソルバーの C コードは使わない)。両ソルバーの角度依存吸音の判定が使う。
paris_zeta() {
	awk -v a="$1" 'function f(z) { return (8/(z*z))*(z + 1 - 2*log(1+z) - 1/(1+z)) }
		BEGIN { lo = 1.5537; hi = 1e9;
			for (i = 0; i < 200; i++) { m = 0.5*(lo+hi); if (f(m) > a) lo = m; else hi = m }
			printf "%.10f", 0.5*(lo+hi) }'
}

# WAV の float32 サンプル列を 1 行 1 値で dump (44 byte 標準ヘッダ想定)
dump() {
	od -An -v -t f4 -j 44 "$1" | awk '{for (i = 1; i <= NF; i++) print $i}'
}

# WAV ヘッダのリトルエンディアン整数 (u16/u32) を取り出す
u16() { od -An -v -t u2 -j "$2" -N 2 "$1" | tr -d ' \t'; }
u32() { od -An -v -t u4 -j "$2" -N 4 "$1" | tr -d ' \t'; }
tag4() { dd if="$1" bs=1 skip="$2" count=4 2>/dev/null; }

echo "--- (f) contract: rigid box (explicit input file name)"
# この 1 ケースだけ入力ファイル名を明示して起動する経路も検証する
d="$WORK/box_modes"
rm -rf "$d"; mkdir -p "$d"
cp "$SRC/box_modes.ofd" "$SRC/box_modes.ofdx" "$d/"
if "$SOLVER" "$d" box_modes.ofd > "$d/stdout.log" 2> "$d/stderr.log"; then
	printf "%-26s -> OK\n" "box_modes run"
else
	printf "%-26s -> NG (solver failed)\n" "box_modes run" >&2
	status=1
fi
for f in rir.wav rir_mid.wav metadata.json metrics.json solver.log; do
	if [ -s "$d/$f" ]; then
		printf "%-26s -> OK\n" "exists: $f"
	else
		printf "%-26s -> NG (missing)\n" "exists: $f" >&2
		status=1
	fi
done
grep -q "normal end" "$d/solver.log" || { echo "*** no 'normal end' in solver.log" >&2; status=1; }
# fs は仕様式 ceil(c*sqrt(3)/(0.99*dx)) から独立に計算する (dx=0.1 -> 6001)
fs_box=$(awk 'BEGIN{x=343*sqrt(3)/(0.99*0.1); f=int(x); if (f<x) f++; print f}')
chk "metadata sample_rate" "$(grep '"sample_rate"' "$d/metadata.json" | tr -dc '0-9')" "$fs_box" 0
chk "metadata contract_ver" "$(grep '"contract_version"' "$d/metadata.json" | tr -dc '0-9')" 1 0
# WAV ヘッダ : RIFF/WAVE、fmt tag 3 (IEEE float)、mono、32 bit、fs、サイズ整合
[ "$(tag4 "$d/rir.wav" 0)" = "RIFF" ] && [ "$(tag4 "$d/rir.wav" 8)" = "WAVE" ] \
	&& printf "%-26s -> OK\n" "wav RIFF/WAVE tags" \
	|| { printf "%-26s -> NG\n" "wav RIFF/WAVE tags" >&2; status=1; }
chk "wav format tag (float)" "$(u16 "$d/rir.wav" 20)" 3 0
chk "wav channels" "$(u16 "$d/rir.wav" 22)" 1 0
chk "wav bits" "$(u16 "$d/rir.wav" 34)" 32 0
chk "wav sample rate" "$(u32 "$d/rir.wav" 24)" "$fs_box" 0
# T = clamp(1.5*T_Sabine, 0.5, 3.0)。剛壁 (A=0) なので T=3.0 s -> steps = 3*fs
size=$(wc -c < "$d/rir.wav" | tr -d ' \t')
chk "wav file size" "$size" "$(awk -v f="$fs_box" 'BEGIN{print 44 + 4*3*f}')" 0
chk "wav data size field" "$(u32 "$d/rir.wav" 40)" "$(awk -v s="$size" 'BEGIN{print s-44}')" 0
chk "wav riff size field" "$(u32 "$d/rir.wav" 4)" "$(awk -v s="$size" 'BEGIN{print s-8}')" 0
# progress 行 : "progress" を含む行はすべて ^progress <a>/<b>$ 書式で 10 行以上
nprog=$(grep -c "progress" "$d/stdout.log" || true)
ngood=$(grep -Ec "^progress [0-9]+/[0-9]+$" "$d/stdout.log" || true)
if [ "$nprog" -ge 10 ] && [ "$nprog" = "$ngood" ]; then
	printf "%-26s -> OK (%d lines)\n" "progress format" "$nprog"
else
	printf "%-26s -> NG (progress=%s well-formed=%s)\n" "progress format" "$nprog" "$ngood" >&2
	status=1
fi

echo "--- (a) axial modes of the rigid box (analytic: f = c*l/(2L), +-3%)"
# f_100 = 343/8 = 42.875, f_010 = 343/6 = 57.1667, f_001 = 343/5 = 68.6 Hz。
# 走査 DFT (刻み 0.1 Hz、窓 ±3.5% — 隣接モード 71.46 Hz を含まない)。
# 導出・格子分散の評価は box_modes.ofd のコメント参照。
dump "$d/rir.wav" > "$d/rir.txt"
awk -v fs="$fs_box" -v pi="$PI" '
	{ s[NR] = $1 }
	END {
		n = NR; nt = 3;
		T[1] = 42.875; T[2] = 57.1666667; T[3] = 68.6;
		bad = 0;
		for (m = 1; m <= nt; m++) {
			fe = T[m]; best = -1; bf = 0;
			for (f = fe * 0.965; f <= fe * 1.035; f += 0.1) {
				cr = 0; ci = 0; w = 2 * pi * f / fs;
				for (k = 1; k <= n; k++) { cr += s[k] * cos(w * k); ci += s[k] * sin(w * k) }
				a = cr * cr + ci * ci;
				if (a > best) { best = a; bf = f }
			}
			dv = (bf - fe) / fe; ad = (dv < 0) ? -dv : dv;
			printf "%-26s actual=%.6g expected=%.6g -> %s %+.4f%%\n",
				"mode " fe " Hz", bf, fe, (ad <= 0.03) ? "OK" : "NG", dv * 100;
			if (ad > 0.03) bad = 1;
		}
		exit bad
	}' "$d/rir.txt" || status=1

echo "--- (d) energy conservation with rigid walls (< 0.5 dB)"
# 全壁剛体 + DC の無い音源 -> 離散系は無損失。受音点 2 点の平均自乗圧を
# 1.4 s 窓 2 つで比較する (根拠は box_modes.ofd のコメント)。
dump "$d/rir_mid.wav" > "$d/rir_mid.txt"
awk -v fs="$fs_box" '
	{ t = FNR / fs; s = $1;
	  if (t > 0.2 && t <= 1.6) e1 += s * s;
	  else if (t > 1.6 && t <= 3.0) e2 += s * s }
	END {
		db = 10 * log(e1 / e2) / log(10); ad = (db < 0) ? -db : db;
		printf "%-26s decay=%.4f dB -> %s (<= 0.5 dB)\n", "rigid-box energy", db, (ad <= 0.5) ? "OK" : "NG";
		exit (ad <= 0.5) ? 0 : 1
	}' "$d/rir.txt" "$d/rir_mid.txt" || status=1

echo "--- (b) tube end reflection R = sqrt(1-alpha) (+-3%)"
# 測定は窓内エネルギー比 sqrt(E_refl/E_inc) — 無損失 1D 格子では窓内
# エネルギーは伝搬不変 (Parseval) で、ピーク比の格子分散バイアスを受けない。
# 窓 [2,14] / [15.5,28] / [30,42] ms の導出は tube_a03.ofd のコメント参照。
tube_R() {   # tube_R <case dir> : E 比 2 つ (左端・右端) を出力
	dump "$1/rir.wav" | awk -v fs="$2" '
		{ t = NR / fs; s = $1;
		  if (t >= 0.002 && t <= 0.014) e1 += s * s;
		  else if (t >= 0.0155 && t <= 0.028) e2 += s * s;
		  else if (t >= 0.030 && t <= 0.042) e3 += s * s }
		END { printf "%.9e %.9e", sqrt(e2 / e1), sqrt(e3 / e1) }'
}
fs_tube=$(awk 'BEGIN{x=343*sqrt(3)/(0.99*0.05); f=int(x); if (f<x) f++; print f}')
run_case tube_a03 tube_a03.ofd tube_a03.ofdx && {
	res=$(tube_R "$WORK/tube_a03" "$fs_tube")
	chk "tube a=0.3 R (left)"  "${res% *}" 0.836660027 0.03   # sqrt(0.7)
	chk "tube a=0.3 R (right)" "${res#* }" 0.836660027 0.03
}
run_case tube_a09 tube_a09.ofd tube_a09.ofdx && {
	res=$(tube_R "$WORK/tube_a09" "$fs_tube")
	chk "tube a=0.9 R (left)"  "${res% *}" 0.316227766 0.03   # sqrt(0.1)
	chk "tube a=0.9 R (right)" "${res#* }" 0.316227766 0.03
}

echo "--- (b3) out-of-band alpha must not change the low-band RIR (bit-identical)"
# FDTD は低域担当 (fmax = c/(10 dx))。実効吸音率は**有効帯域と重なるオクターブ
# バンドだけ**の平均で、管では fc <= fmax*sqrt(2) = 970 Hz の 125/250/500 Hz。
# tube_a03_oob は帯域外 (1k/2k/4k) の alpha だけが違う同一の管なので、
# rir.wav はバイト単位で一致しなければならない (許容誤差を置かない厳密判定。
# 6 バンド平均に潰す実装なら実効 alpha が 0.3667 対 0.64 になり必ず落ちる)。
# metadata の使用バンド数もあわせて確認する (追加キー boundary_alpha*)。
run_case tube_a03_oob tube_a03_oob.ofd tube_a03_oob.ofdx && {
	if cmp -s "$WORK/tube_a03/rir.wav" "$WORK/tube_a03_oob/rir.wav"; then
		say_ok "out-of-band alpha ignored" " (rir.wav がビット一致)"
	else
		say_ng "out-of-band alpha ignored"
	fi
	chk "alpha bands used (tube)" \
	    "$(awk -F: '/boundary_alpha_bands_used/ {gsub(/[ ,\r]/, "", $2); print $2}' \
	       "$WORK/tube_a03/metadata.json")" 3 0.001
	chk "alpha band hi (tube)" \
	    "$(awk -F: '/boundary_alpha_band_hi_hz/ {gsub(/[ ,\r]/, "", $2); print $2}' \
	       "$WORK/tube_a03/metadata.json")" 707.1067812 0.001
	chk "effective alpha (tube)" \
	    "$(awk '/boundary_alpha\"/ {gsub(/[^0-9.,]/, "", $0); split($0, v, ","); print v[1]}' \
	       "$WORK/tube_a03/metadata.json")" 0.3 0.001
}

echo "--- (i) angle-dependent absorption (opt-in, Paris' inverse) (+-3%)"
# acoustic.angle_dependent_absorption = true では吸音表の alpha を
# **ランダム入射**として読み、Paris の式を逆に解いた zeta で境界を
# Z = rho c zeta にする。局所反応境界の角度依存性 R(theta) は FDTD の
# 境界更新から自動的に出るので、実装が決めるのは zeta だけ — 判定はそれが
# そのまま出る垂直入射 (準 1D 管) で行う。導出は tube_angle.ofd を参照。
#   alpha_stat = 0.3 -> zeta = 19.766 -> R(0) = (zeta-1)/(zeta+1) = 0.9037
#   (既定動作なら sqrt(0.7) = 0.8367 で -7.4% — 許容の外)
zeta03=$(paris_zeta 0.30)
R_ang=$(awk -v z="$zeta03" 'BEGIN{printf "%.9f", (z - 1)/(z + 1)}')
run_case tube_angle tube_angle.ofd tube_angle.ofdx && {
	res=$(tube_R "$WORK/tube_angle" "$fs_tube")
	chk "tube angle-dep R (left)"  "${res% *}" "$R_ang" 0.03
	chk "tube angle-dep R (right)" "${res#* }" "$R_ang" 0.03
	# 実際に境界へ入れた zeta (metadata の追加キー) が Paris の逆解と一致
	chk "tube angle-dep zeta" \
	    "$(awk '/boundary_zeta/ {gsub(/[^0-9.,]/, "", $0); split($0, v, ","); print v[1]}' \
	       "$WORK/tube_angle/metadata.json")" "$zeta03" 0.001
	ok_flag=$(grep -c "angle-dependent absorption" "$WORK/tube_angle/solver.log")
	[ "$ok_flag" -ge 1 ] && say_ok "angle-dep logged" || say_ng "angle-dep logged"
}
# opt-in の確認 : false を明示した入力は既定 (キー無し) と rir.wav がバイト一致
rm -rf "$WORK/tube_angle_off"; mkdir -p "$WORK/tube_angle_off"
cp "$SRC/tube_a03.ofd" "$WORK/tube_angle_off/"
sed 's/"angle_dependent_absorption": true/"angle_dependent_absorption": false/' \
	"$SRC/tube_angle.ofdx" > "$WORK/tube_angle_off/tube_a03.ofdx"
if "$SOLVER" "$WORK/tube_angle_off" > /dev/null 2>&1 &&
   cmp -s "$WORK/tube_a03/rir.wav" "$WORK/tube_angle_off/rir.wav"; then
	say_ok "angle-dep opt-in" " (false 指定が既定とビット一致)"
else
	say_ng "angle-dep opt-in"
fi
# alpha > 0.9512 (局所反応の実インピーダンスで表せる上限) は正直にクランプ +
# warning。完全吸音と偽らない (anechoic は alpha = 1)。
rm -rf "$WORK/tube_angle_clamp"; mkdir -p "$WORK/tube_angle_clamp"
cp "$SRC/anechoic.ofd" "$WORK/tube_angle_clamp/"
sed 's/"acoustic": {/"acoustic": { "angle_dependent_absorption": true,/' \
	"$SRC/anechoic.ofdx" > "$WORK/tube_angle_clamp/anechoic.ofdx"
if "$SOLVER" "$WORK/tube_angle_clamp" > /dev/null 2>&1 &&
   grep -q "warning: some alpha exceed" "$WORK/tube_angle_clamp/solver.log"; then
	say_ok "angle-dep alpha clamp" " (alpha=1 を警告してクランプ)"
else
	say_ng "angle-dep alpha clamp"
fi

echo "--- (o) absorbing obstacle face (.ofdx acoustic.obstacles, +-3% / bit-identical)"
# 障害物の材質を FDTD でも扱う。tube_obstacle は tube_a03 の管を 9 m に延ばして
# x = 8..9 m を障害物で埋めたもの — その面 (x = 8 m) は tube_a03 の右端の壁と
# 同じ位置で、alpha も同じ。障害物の面は外壁と同じ半陰的インピーダンス更新
# なので、R = sqrt(0.7) かつ rir.wav が tube_a03 とバイト一致する (導出は
# tube_obstacle.ofd)。キーを外せば従来どおり剛体 (R = 1)、幾何音響専用の
# acoustic.ga.obstacles は FDTD では読まない。
run_case tube_obstacle tube_obstacle.ofd tube_obstacle.ofdx && {
	res=$(tube_R "$WORK/tube_obstacle" "$fs_tube")
	chk "obstacle face R (a=0.3)" "${res#* }" 0.836660027 0.03   # sqrt(0.7)
	if cmp -s "$WORK/tube_a03/rir.wav" "$WORK/tube_obstacle/rir.wav"; then
		say_ok "obstacle face == wall" " (tube_a03 と rir.wav がビット一致)"
	else
		say_ng "obstacle face == wall"
	fi
	if grep -q '"boundary_alpha": 0.3, "boundary_zeta": [0-9.]*, "impedance_faces": 1 }' \
	        "$WORK/tube_obstacle/metadata.json"; then
		say_ok "obstacle metadata" " (geometry_voxels: alpha 0.3, 1 face)"
	else
		say_ng "obstacle metadata"
	fi
}
tube_variant() {   # tube_variant <case> <sed 式> : tube_obstacle の .ofdx だけを変えて実行
	rm -rf "$WORK/$1"; mkdir -p "$WORK/$1"
	cp "$SRC/tube_obstacle.ofd" "$WORK/$1/"
	sed "$2" "$SRC/tube_obstacle.ofdx" > "$WORK/$1/tube_obstacle.ofdx"
	"$SOLVER" "$WORK/$1" > /dev/null 2> "$WORK/$1/stderr.log"
}
# キーなし -> 障害物は剛体のまま (従来動作) : 右端の反射 R = 1
if tube_variant tube_obs_rigid '/"obstacles":/d'; then
	res=$(tube_R "$WORK/tube_obs_rigid" "$fs_tube")
	chk "obstacle default rigid R" "${res#* }" 1.0 0.03
else
	say_ng "obstacle default rigid R" " (solver failed)"
fi
# 幾何音響専用の acoustic.ga.obstacles だけ -> FDTD は読まない (剛体と同一)
if tube_variant tube_obs_gaonly 's/^    "obstacles": \(.*\),$/    "ga": { "obstacles": \1 },/' &&
   cmp -s "$WORK/tube_obs_rigid/rir.wav" "$WORK/tube_obs_gaonly/rir.wav"; then
	say_ok "FDTD ignores ga.obstacles" " (剛体のときとビット一致)"
else
	say_ng "FDTD ignores ga.obstacles"
fi
# 角度依存吸音も障害物の面に効く : tube_angle (外壁で同じ設定) とビット一致
if tube_variant tube_obs_angle 's/"acoustic": {/"acoustic": { "angle_dependent_absorption": true,/' &&
   cmp -s "$WORK/tube_angle/rir.wav" "$WORK/tube_obs_angle/rir.wav"; then
	say_ok "obstacle angle-dep == wall" " (tube_angle とビット一致)"
else
	say_ng "obstacle angle-dep == wall"
fi
# 存在しない geometry を指す行は非零終了 (幾何音響側と同じ規則)
if tube_variant tube_obs_bad 's/"geometry": 1,/"geometry": 9,/'; then
	say_ng "obstacle bad index exit" " (should fail)"
elif grep -q "acoustic.obstacles: geometry = 9" "$WORK/tube_obs_bad/stderr.log"; then
	say_ok "obstacle bad index exit" " (refused with the reason)"
else
	say_ng "obstacle bad index exit" " (no reason on stderr)"
fi

echo "--- (p) in-band frequency-dependent impedance (opt-in, |R(f)| +-3% / bit-identical)"
# acoustic.frequency_dependent_impedance = true : 境界を受動 1 次素子
# zeta(w) = r + k/(i w) (剛性型、alpha が高域ほど大) / r + i w m (質量型) にし、
# 有効帯域内の最低・最高バンド (管では 125 / 500 Hz) で |R| = sqrt(1-alpha_b)
# に厳密に合わせる。測定はバンド中心の DFT 振幅比 (窓と導出は tube_fd.ofd)。
# 中間バンド (250 Hz) の期待値は下の awk が閉形式から r, k (m) を独立に解いて
# 作る (ソルバーの C コードは使わない)。
fd_R() {   # fd_R <case dir> : |R| at 125 / 250 / 500 Hz (窓 [0,34] / [34,90] ms)
	dump "$1/rir.wav" | awk -v fs="$fs_tube" -v pi="$PI" '
		{ t = NR / fs; if (t > 0.090) next;
		  for (b = 0; b < 3; b++) { w = 2 * pi * 125 * 2^b * t;
		    if (t < 0.034) { ir[b] += $1 * cos(w); ii[b] += $1 * sin(w) }
		    else           { rr[b] += $1 * cos(w); ri[b] += $1 * sin(w) } } }
		END { for (b = 0; b < 3; b++)
		        printf "%s%.9e", (b ? " " : ""), sqrt((rr[b]^2 + ri[b]^2) / (ir[b]^2 + ii[b]^2)) }'
}
fd_model() {   # fd_model <alpha_125> <alpha_500> : 閉形式のフィット -> "|R(250)| r x2"
	awk -v a1="$1" -v a2="$2" -v fs="$fs_tube" -v pi="$PI" '
		function wt(f) { return 2 * fs * sin(pi * f / fs) / cos(pi * f / fs) }
		BEGIN { A1 = 1 - a1; A2 = 1 - a2; c1 = (1 + A1)/(1 - A1); c2 = (1 + A2)/(1 - A2);
		  w1 = wt(125); w2 = wt(500); wm = wt(250); q = (w2 / w1)^2;
		  stiff = (A1 > A2); D = stiff ? q * c2 - c1 : q * c1 - c2;
		  r = (D + sqrt(D * D - (q - 1)^2)) / (q - 1);
		  x2 = sqrt(-r * r + 2 * r * c2 - 1);
		  x = stiff ? -x2 * w2 / wm : x2 * wm / w2;
		  R = sqrt(((r - 1)^2 + x * x) / ((r + 1)^2 + x * x));
		  printf "%.9f %.9f %.9f", R, r, stiff ? x2 * w2 : x2 / w2 }'
}
run_case tube_fd tube_fd.ofd tube_fd.ofdx && {
	res=$(fd_R "$WORK/tube_fd")
	r125=${res%% *}; r500=${res##* }; r250=${res#* }; r250=${r250%% *}
	mod=$(fd_model 0.2 0.6)
	chk "fd stiffness |R| 125 Hz" "$r125" 0.894427191 0.03   # sqrt(0.8)
	chk "fd stiffness |R| 250 Hz" "$r250" "${mod%% *}" 0.03  # 1 次素子のモデル値
	chk "fd stiffness |R| 500 Hz" "$r500" 0.632455532 0.03   # sqrt(0.4)
	# metadata の k (追加キー boundary_fd_impedance) が閉形式の解と一致
	chk "fd stiffness k (metadata)" \
	    "$(awk '/"model": "stiffness"/ {sub(/.*"k_per_s": /, ""); sub(/ }.*/, ""); print; exit}' \
	       "$WORK/tube_fd/metadata.json")" "${mod##* }" 0.001
}
fd_variant() {   # fd_variant <case> <ofd> <ofdx の元> <sed 式> : .ofdx だけを変えて実行
	rm -rf "$WORK/$1"; mkdir -p "$WORK/$1"
	cp "$SRC/$2" "$WORK/$1/"
	sed "$4" "$SRC/$3" > "$WORK/$1/${2%.ofd}.ofdx"
	"$SOLVER" "$WORK/$1" > /dev/null 2> "$WORK/$1/stderr.log"
}
# 質量型 : alpha を逆順にした同じ管 (高域ほど反射) — 125 / 500 Hz の期待値も入れ替わる
if fd_variant tube_fd_mass tube_fd.ofd tube_fd.ofdx \
       's/\[0.2, 0.35, 0.6, 0.6, 0.6, 0.6\]/[0.6, 0.4, 0.2, 0.2, 0.2, 0.2]/'; then
	res=$(fd_R "$WORK/tube_fd_mass")
	r125=${res%% *}; r500=${res##* }; r250=${res#* }; r250=${r250%% *}
	mod=$(fd_model 0.6 0.2)
	chk "fd mass |R| 125 Hz" "$r125" 0.632455532 0.03   # sqrt(0.4)
	chk "fd mass |R| 250 Hz" "$r250" "${mod%% *}" 0.03
	chk "fd mass |R| 500 Hz" "$r500" 0.894427191 0.03   # sqrt(0.8)
	chk "fd mass m (metadata)" \
	    "$(awk '/"model": "mass"/ {sub(/.*"m_s": /, ""); sub(/,.*/, ""); print; exit}' \
	       "$WORK/tube_fd_mass/metadata.json")" "${mod##* }" 0.001
else
	say_ng "fd mass" " (solver failed)"
fi
# opt-in : false 指定はキー省略 (従来の帯域内平均 1 値) とバイト一致
fd_variant tube_fd_off tube_fd.ofd tube_fd.ofdx '/"frequency_dependent_impedance"/d' || :
if fd_variant tube_fd_false tube_fd.ofd tube_fd.ofdx \
       's/"frequency_dependent_impedance": true/"frequency_dependent_impedance": false/' &&
   cmp -s "$WORK/tube_fd_off/rir.wav" "$WORK/tube_fd_false/rir.wav"; then
	say_ok "fd opt-in" " (false 指定が既定とビット一致)"
else
	say_ng "fd opt-in"
fi
# 帯域内が同値 (tube_a03 は 125/250/500 Hz = 0.3) なら周波数非依存のまま (ビット一致)
if fd_variant tube_fd_flat tube_a03.ofd tube_a03.ofdx \
       's/"acoustic": {/"acoustic": { "frequency_dependent_impedance": true,/' &&
   cmp -s "$WORK/tube_a03/rir.wav" "$WORK/tube_fd_flat/rir.wav"; then
	say_ok "fd flat bands unchanged" " (tube_a03 とビット一致)"
else
	say_ng "fd flat bands unchanged"
fi
# 1 次素子で実現できない傾き (1 オクターブ半で 0.3 -> 0.9) は warning + 従来の平均に戻す
fd_variant tube_fd_steep_off tube_fd.ofd tube_fd.ofdx \
	'/"frequency_dependent_impedance"/d; s/\[0.2, 0.35, 0.6, 0.6, 0.6, 0.6\]/[0.3, 0.6, 0.9, 0.9, 0.9, 0.9]/' || :
if fd_variant tube_fd_steep tube_fd.ofd tube_fd.ofdx \
       's/\[0.2, 0.35, 0.6, 0.6, 0.6, 0.6\]/[0.3, 0.6, 0.9, 0.9, 0.9, 0.9]/' &&
   grep -q "warning: wall 0: frequency-dependent impedance not realizable" \
        "$WORK/tube_fd_steep/solver.log" &&
   cmp -s "$WORK/tube_fd_steep_off/rir.wav" "$WORK/tube_fd_steep/rir.wav"; then
	say_ok "fd unrealizable fallback" " (warning + 平均 1 値とビット一致)"
else
	say_ng "fd unrealizable fallback"
fi
# 両端のバンドが同値で中間だけ違う表は 1 次素子では表せない : 平均 1 値のまま
# (ビット一致) だが、黙って無視せず warning を出す
fd_variant tube_fd_peak_off tube_fd.ofd tube_fd.ofdx \
	'/"frequency_dependent_impedance"/d; s/\[0.2, 0.35, 0.6, 0.6, 0.6, 0.6\]/[0.3, 0.6, 0.3, 0.3, 0.3, 0.3]/' || :
if fd_variant tube_fd_peak tube_fd.ofd tube_fd.ofdx \
       's/\[0.2, 0.35, 0.6, 0.6, 0.6, 0.6\]/[0.3, 0.6, 0.3, 0.3, 0.3, 0.3]/' &&
   grep -q "warning: wall 0: frequency-dependent impedance not realizable" \
        "$WORK/tube_fd_peak/solver.log" &&
   cmp -s "$WORK/tube_fd_peak_off/rir.wav" "$WORK/tube_fd_peak/rir.wav"; then
	say_ok "fd mid-band peak fallback" " (warning + 平均 1 値とビット一致)"
else
	say_ng "fd mid-band peak fallback"
fi
# 角度依存吸音とは併用しない : warning + 角度依存だけのときとビット一致
fd_variant tube_fd_ang_only tube_fd.ofd tube_fd.ofdx \
	's/"frequency_dependent_impedance": true/"angle_dependent_absorption": true/' || :
if fd_variant tube_fd_ang tube_fd.ofd tube_fd.ofdx \
       's/"frequency_dependent_impedance": true,/"frequency_dependent_impedance": true, "angle_dependent_absorption": true,/' &&
   grep -q "not combined with angle_dependent_absorption" "$WORK/tube_fd_ang/solver.log" &&
   cmp -s "$WORK/tube_fd_ang_only/rir.wav" "$WORK/tube_fd_ang/rir.wav"; then
	say_ok "fd + angle-dep refused" " (warning + 角度依存のみとビット一致)"
else
	say_ng "fd + angle-dep refused"
fi
# 障害物の面も同じ周波数依存の境界 (剛性型の状態 psi を含めて外壁と同じ式) :
# tube_obstacle の障害物の面 = tube_a03 の右端の壁 -> rir.wav がビット一致
# (alpha は帯域内平均 0.25 — 両ケースの計算時間が同じ 3 s に飽和する値)
fd_sed='s/\[0.3, 0.3, 0.3, 0.4, 0.4, 0.5\]/[0.1, 0.25, 0.4, 0.4, 0.4, 0.4]/g; s/"acoustic": {/"acoustic": { "frequency_dependent_impedance": true,/'
fd_variant tube_fd_wall tube_a03.ofd tube_a03.ofdx "$fd_sed" || :
if tube_variant tube_fd_obs "$fd_sed" &&
   grep -q "obstacle 1: frequency-dependent impedance (stiffness)" "$WORK/tube_fd_obs/solver.log" &&
   cmp -s "$WORK/tube_fd_wall/rir.wav" "$WORK/tube_fd_obs/rir.wav"; then
	say_ok "fd obstacle face == wall" " (剛性型の外壁とビット一致)"
else
	say_ng "fd obstacle face == wall"
fi

echo "--- (c) direct sound arrival t = t0 + r/c"
# 全壁 alpha=1 の部屋で r=3.0 m。受音波形は s(t) の時間微分 (Ricker 型、
# 対称) なので |p| ピークはパルス中心に一致する。許容 sigma + 2/fs の
# 根拠は anechoic.ofd のコメント参照。
run_case anechoic anechoic.ofd anechoic.ofdx && {
	dump "$WORK/anechoic/rir.wav" | awk -v fs="$fs_box" -v pi="$PI" '
		BEGIN { sg = 20 * 0.1 / (pi * 343); t0 = 5 * sg; te = t0 + 3.0 / 343;
		        w = 3 * sg; tol = sg + 2 / fs }
		{ t = NR / fs; a = ($1 < 0) ? -$1 : $1;
		  if (t >= te - w && t <= te + w && a > pk) { pk = a; tp = t } }
		END {
			d = tp - te; ad = (d < 0) ? -d : d;
			printf "%-26s actual=%.6g expected=%.6g -> %s (tol %.4g s)\n",
				"direct arrival [s]", tp, te, (ad <= tol) ? "OK" : "NG", tol;
			exit (ad <= tol) ? 0 : 1
		}' || status=1
}

echo "--- smoke: rigid obstacles + default absorption (no .ofdx)"
run_case box_pillar box_pillar.ofd && {
	d="$WORK/box_pillar"
	grep -q "normal end" "$d/solver.log" \
		&& printf "%-26s -> OK\n" "box_pillar normal end" \
		|| { printf "%-26s -> NG\n" "box_pillar normal end" >&2; status=1; }
	# 複数 feed の warning が明示されること (v1 仕様)。円柱 (shape 13) は
	# 外接箱で近似せず形状どおりにボクセル化され、その結果がログに出る
	# (形状の精度そのものは下の (v) で解析値と比べる)。
	grep -q "warning: 2 feeds" "$d/solver.log" \
		&& printf "%-26s -> OK\n" "multi-feed warning" \
		|| { printf "%-26s -> NG\n" "multi-feed warning" >&2; status=1; }
	if grep -q "voxelizer: geometry #2 shape 13 -> 40 cells" "$d/solver.log" &&
	   ! grep -q "AABB" "$d/solver.log"; then
		say_ok "exact voxelization log"
	else
		say_ng "exact voxelization log"
	fi
	# 吸音表なし -> 既定 alpha=0.1 の 6 面から T_Sabine = 0.409 s (導出は .ofd)
	chk "default-alpha T_Sabine" "$(awk -F: '/t_sabine_s/ {gsub(/[ ,\r]/, "", $2); print $2}' "$d/metrics.json")" 0.4093 0.01
}

echo "--- (v) exact voxelization of every shape (volume +-5%, centroid +-dx/2)"
# 本家 OpenFDTD の 13 種の shape を形状どおりに剛体化すること。期待値は
# .ofd の geometry 行から下の awk が**解析的に**計算する (楕円体 pi/6 LxLyLz、
# 円柱 pi/4 LxLyLz、三角柱 L*面積、錐台 L*int a b dt — 導出・許容の根拠は
# voxel_shapes.ofd)。ソルバーの内外判定は使わない。
vox_expect() {   # vox_expect <ofd> : 1 行 1 形状 "shape V cx cy cz wx wy wz"
	awk 'function ab(x) { return (x < 0) ? -x : x }
		function mx(a, b) { return (a > b) ? a : b }
		function mn(a, b) { return (a < b) ? a : b }
		BEGIN { PI = atan2(0, -1) }
		/^geometry *=/ {
			line = $0; sub(/^geometry *= */, "", line)
			n = split(line, f, /[ \t]+/); s = f[2] + 0
			for (i = 0; i < 8; i++) g[i] = (i + 3 <= n) ? f[i + 3] + 0 : 0
			if (s == 1 || s == 2 || (s >= 11 && s <= 13)) {
				for (a = 0; a < 3; a++) {
					w[a] = ab(g[2*a + 1] - g[2*a]); c[a] = (g[2*a] + g[2*a + 1]) / 2
				}
				V = w[0] * w[1] * w[2] * ((s == 1) ? 1 : (s == 2) ? PI / 6 : PI / 4)
			} else if (s >= 31 && s <= 33) {
				ax = s - 31; u = (ax + 1) % 3; v = (ax + 2) % 3
				w[ax] = ab(g[1] - g[0]); c[ax] = (g[0] + g[1]) / 2
				c[u] = (g[2] + g[3] + g[4]) / 3; c[v] = (g[5] + g[6] + g[7]) / 3
				w[u] = mx(mx(g[2], g[3]), g[4]) - mn(mn(g[2], g[3]), g[4])
				w[v] = mx(mx(g[5], g[6]), g[7]) - mn(mn(g[5], g[6]), g[7])
				V = w[ax] * ab((g[3] - g[2]) * (g[7] - g[5]) - (g[6] - g[5]) * (g[4] - g[2])) / 2
			} else {
				ax = (s % 10) - 1; u = (ax + 1) % 3; v = (ax + 2) % 3
				L = g[1] - g[0]; a1 = g[4]; b1 = g[5]; da = g[6] - a1; db = g[7] - b1
				I0 = a1 * b1 + (a1 * db + b1 * da) / 2 + da * db / 3
				I1 = a1 * b1 / 2 + (a1 * db + b1 * da) / 3 + da * db / 4
				V = ab(L) * I0 * ((s < 50) ? 1 : PI / 4)
				c[ax] = g[0] + L * I1 / I0; c[u] = g[2]; c[v] = g[3]
				w[ax] = ab(L); w[u] = mx(a1, g[6]); w[v] = mx(b1, g[7])
			}
			printf "%d %.10g %.10g %.10g %.10g %.10g %.10g %.10g\n", s, V, c[0], c[1], c[2], w[0], w[1], w[2]
		}' "$1"
}
vox_actual() {   # vox_actual <metadata.json> : "shape cells V cx cy cz x1 x2 y1 y2 z1 z2"
	awk '/"geometry_voxels"/ { on = 1; next }
		on && /\]/ && !/"shape"/ { on = 0 }
		on && /"shape"/ { l = $0; gsub(/"[a-z_0-9]+":/, "", l); gsub(/[][{},]/, " ", l)
			$0 = l; $1 = $1; print }' "$1"
}
# (v-a) 形状の精度 : 受音点 #1〜#4 を外した入力で測る (受音点の受理と切り離し、
# 形状の誤りが体積・重心・外接範囲のずれとして必ず読めるようにする)
rm -rf "$WORK/voxel_vol"; mkdir -p "$WORK/voxel_vol"
sed -e '/^point = z 0.125 0.175 0.125$/d' -e '/^point = z 1.125 0.175 0.125$/d' \
    -e '/^point = z 1.525 0.375 0.125$/d' -e '/^point = z 2.225 0.175 0.475$/d' \
	"$SRC/voxel_shapes.ofd" > "$WORK/voxel_vol/voxel_shapes.ofd"
cp "$SRC/voxel_shapes.ofdx" "$WORK/voxel_vol/"
if "$SOLVER" "$WORK/voxel_vol" > /dev/null 2> "$WORK/voxel_vol/stderr.log"; then
	d="$WORK/voxel_vol"
	vox_expect "$SRC/voxel_shapes.ofd" > "$d/vox_expect.txt"
	vox_actual "$d/metadata.json" > "$d/vox_actual.txt"
	paste -d ' ' "$d/vox_expect.txt" "$d/vox_actual.txt" > "$d/vox_pair.txt"
	[ "$(wc -l < "$d/vox_pair.txt")" -eq 13 ] || say_ng "voxel shape count" " ($(wc -l < "$d/vox_pair.txt") lines)"
	while read -r line; do
		echo "$line" | awk '{
			s = $1; Ve = $2; Va = $11; dv = (Va - Ve) / Ve; adv = (dv < 0) ? -dv : dv
			dc = 0; dw = 0
			for (a = 0; a < 3; a++) {
				e = $(3 + a) - $(12 + a); if (e < 0) e = -e; if (e > dc) dc = e
				e = $(6 + a) - ($(16 + 2*a) - $(15 + 2*a)); if (e < 0) e = -e; if (e > dw) dw = e
			}
			ok = (adv <= 0.05 && dc <= 0.025 && dw <= 0.1 && $9 == s)
			printf "%-26s V=%.5f expected=%.5f %+.2f%%, |dc|<=%.3f |dw|<=%.3f m -> %s\n",
			       sprintf("voxel shape %d", s), Va, Ve, dv * 100, dc, dw, ok ? "OK" : "NG"
			exit ok ? 0 : 1 }' || status=1
	done < "$d/vox_pair.txt"
else
	say_ng "voxel shapes run" " ($(head -1 "$WORK/voxel_vol/stderr.log"))"
fi
# (v-b) 受音点 #1〜#4 は外接箱の内側だが形状の外 (#2〜#4 は円柱の軸を取り
# 違えると形状の中になる位置)。正常終了 = 形状どおりに判定されている。
rm -rf "$WORK/voxel_shapes"; mkdir -p "$WORK/voxel_shapes"
cp "$SRC/voxel_shapes.ofd" "$SRC/voxel_shapes.ofdx" "$WORK/voxel_shapes/"
if "$SOLVER" "$WORK/voxel_shapes" > /dev/null 2> "$WORK/voxel_shapes/stderr.log" &&
   grep -q "normal end" "$WORK/voxel_shapes/solver.log"; then
	say_ok "voxel AABB-only points" " (外接箱の隅の受音点 4 点を受理)"
else
	say_ng "voxel AABB-only points" " ($(head -1 "$WORK/voxel_shapes/stderr.log"))"
fi
# 形状の中の受音点は (外接箱ではなく) 形状の判定で拒否され、どの形状かを名指しする
rm -rf "$WORK/voxel_inside"; mkdir -p "$WORK/voxel_inside"
sed 's/^point = z 0.125 0.175 0.125$/point = z 0.425 0.425 0.375/' \
	"$SRC/voxel_shapes.ofd" > "$WORK/voxel_inside/voxel_shapes.ofd"
cp "$SRC/voxel_shapes.ofdx" "$WORK/voxel_inside/"
if "$SOLVER" "$WORK/voxel_inside" > /dev/null 2> "$WORK/voxel_inside/stderr.log"; then
	say_ng "voxel inside-point exit" " (accepted a point inside the ellipsoid)"
elif grep -q "inside rigid geometry #1 (shape 2)" "$WORK/voxel_inside/stderr.log"; then
	say_ok "voxel inside-point exit" " (refused, names geometry #1)"
else
	say_ng "voxel inside-point exit" " (no reason on stderr)"
fi

echo "--- (e) determinism (bit-identical reruns and thread invariance)"
# 乱数不使用。OpenMP 並列 (p 更新・v 更新のセルループ) はリダクションを
# 持たないので、スレッド数によらずビット単位で一致する (OpenPEEC と同じ原則)。
d="$WORK/box_pillar"
cp "$d/rir.wav" "$d/rir_run1.wav"
if "$SOLVER" "$d" > /dev/null 2>&1 && cmp -s "$d/rir_run1.wav" "$d/rir.wav"; then
	printf "%-26s -> OK (2 回実行がビット一致)\n" "rerun determinism"
else
	printf "%-26s -> NG\n" "rerun determinism" >&2
	status=1
fi
OMP_NUM_THREADS=1 "$SOLVER" "$d" > /dev/null 2>&1
cp "$d/rir.wav" "$d/rir_n1.wav"
OMP_NUM_THREADS=4 "$SOLVER" "$d" > /dev/null 2>&1
if cmp -s "$d/rir_n1.wav" "$d/rir.wav"; then
	printf "%-26s -> OK (1 と 4 スレッドがビット一致)\n" "thread invariance"
else
	printf "%-26s -> NG\n" "thread invariance" >&2
	status=1
fi

echo "--- (g) receiver names from the .ofdx sidecar (GUI 連携)"
# GUI (OpenFDTD-X) は受音点名を .ofdx acoustic.receivers[] に持ち、.ofd の
# point 行には名前を書かない。座標一致で名前を引き当て、rir_<受音点名>.wav
# を出すことで GUI の「フォルダから自動割当」(名前照合) と噛み合う。
# 期待するファイル名の根拠は named_recv.ofd の先頭コメント。
run_case named_recv named_recv.ofd named_recv.ofdx && {
	d="$WORK/named_recv"
	for f in "rir.wav" "rir_マイク_1.wav" "rir_mic-B.wav" "rir_3.wav"; do
		if [ -f "$d/$f" ]; then
			printf "%-26s -> OK\n" "named recv: $f"
		else
			printf "%-26s -> NG (missing)\n" "named recv: $f" >&2; status=1
		fi
	done
	# 無効行 (enabled=false) と座標の合わない行は名前を配らない
	if [ -f "$d/rir_disabled.wav" ] || [ -f "$d/rir_elsewhere.wav" ]; then
		printf "%-26s -> NG (disabled/unmatched row was used)\n" "named recv: filtering" >&2
		status=1
	else
		printf "%-26s -> OK (disabled と不一致行は無視)\n" "named recv: filtering"
	fi
}

echo "--- (f) error paths (honest non-zero exit, no fabricated output)"
# 入力なし
rm -rf "$WORK/empty"; mkdir -p "$WORK/empty"
if "$SOLVER" "$WORK/empty" > /dev/null 2> "$WORK/empty/stderr.log"; then
	printf "%-26s -> NG (should fail)\n" "no-input exit" >&2; status=1
elif [ -s "$WORK/empty/stderr.log" ] && [ ! -f "$WORK/empty/rir.wav" ]; then
	printf "%-26s -> OK (non-zero, stderr reason, no rir.wav)\n" "no-input exit"
else
	printf "%-26s -> NG (missing stderr reason or fabricated rir)\n" "no-input exit" >&2; status=1
fi
# セル総数 > 3000 万
rm -rf "$WORK/toolarge"; mkdir -p "$WORK/toolarge"
cp "$SRC/toolarge.ofd" "$WORK/toolarge/"
if "$SOLVER" "$WORK/toolarge" > /dev/null 2> "$WORK/toolarge/stderr.log"; then
	printf "%-26s -> NG (should fail)\n" "30M-cell limit" >&2; status=1
elif grep -qi "coarsen" "$WORK/toolarge/stderr.log" && [ ! -f "$WORK/toolarge/rir.wav" ]; then
	printf "%-26s -> OK (refused with mesh advice)\n" "30M-cell limit"
else
	printf "%-26s -> NG (no advice in stderr)\n" "30M-cell limit" >&2; status=1
fi
# 引数なし (usage)
if "$SOLVER" > /dev/null 2>&1; then
	printf "%-26s -> NG (should fail)\n" "usage exit" >&2; status=1
else
	printf "%-26s -> OK\n" "usage exit"
fi


echo "--- (h) multi-source superposition (linearity, .ofdx acoustic.multi_source)"
# super2.ofd の 2 feed を multi_source で同時発火した RIR は、各 feed 単独の
# RIR の標本ごとの和に一致する (離散更新の線形性 — 導出と許容誤差の根拠は
# super2.ofd の先頭コメント。float32 量子化 ~6e-8 が支配、許容 1e-5)。
for v in ab a b; do rm -rf "$WORK/super_$v"; mkdir -p "$WORK/super_$v"; done
cp "$SRC/super2.ofd" "$SRC/super2.ofdx" "$WORK/super_ab/"
grep -v "^feed = z 3.15" "$SRC/super2.ofd" > "$WORK/super_a/super2.ofd"
cp "$SRC/super2.ofdx" "$WORK/super_a/"
grep -v "^feed = z 0.55" "$SRC/super2.ofd" > "$WORK/super_b/super2.ofd"
cp "$SRC/super2.ofdx" "$WORK/super_b/"
sup_ok=1
for v in ab a b; do
	"$SOLVER" "$WORK/super_$v" > /dev/null 2>&1 || sup_ok=0
done
if [ "$sup_ok" = "1" ]; then
	for v in ab a b; do dump "$WORK/super_$v/rir.wav" > "$WORK/super_$v/rir.txt"; done
	paste "$WORK/super_ab/rir.txt" "$WORK/super_a/rir.txt" "$WORK/super_b/rir.txt" | awk \
		'{ dd = $1 - ($2 + $3); e2 += dd * dd; r2 += $1 * $1 }
		END {
			rel = sqrt(e2 / r2);
			printf "%-26s L2 rel err=%.3e -> %s (<= 1e-5)\n", "fdtd superposition", rel, (rel <= 1e-5) ? "OK" : "NG";
			exit (rel <= 1e-5) ? 0 : 1
		}' || status=1
	grep -q '"multi_source": true' "$WORK/super_ab/metadata.json" \
		&& say_ok "fdtd multi_source metadata" || say_ng "fdtd multi_source metadata"
	grep -Fq '"pos_m": [3.15, 2.35, 1.95]' "$WORK/super_ab/metadata.json" \
		&& say_ok "fdtd sources listed" || say_ng "fdtd sources listed"
else
	say_ng "fdtd superposition" " (solver failed)"
fi

echo "--- (h2) per-feed gain/delay (.ofdx acoustic.feeds, ADR-0010 Decision 7)"
# ゲイン 0.5 は 2 の冪なので IEEE の丸めと厳密に可換 : gain = 0.5 の RIR は
# gain = 1 の RIR の**ビット等価な** 0.5 倍 (期待値はコードと独立な IEEE 754
# の性質)。遅延 5 ms はパルス中心の移動そのもの (|p| ピークが 5 ms 動く)。
# 重ね合わせは (h) と同じ線形性。導出は super2.ofd の先頭コメント参照。
for v in gab ga gb; do rm -rf "$WORK/super_$v"; mkdir -p "$WORK/super_$v"; done
mk_feeds() {   # mk_feeds <入> <出> <feeds 配列> : multi_source 行に併記
	# (BSD sed は置換文字列の \n を解さないので 1 行に足す)。キーが
	# acoustic.feeds なのは、GUI が acoustic.sources を音源一覧として
	# 既に使っているため (ADR-0010 Decision 7 — 意味の違う 2 つを同じキーに
	# 載せない)。
	sed "s/\"multi_source\": true,/\"multi_source\": true, \"feeds\": $3,/" \
		"$1" > "$2"
}
cp "$SRC/super2.ofd" "$WORK/super_gab/"
mk_feeds "$SRC/super2.ofdx" "$WORK/super_gab/super2.ofdx" \
	'[ { "gain": 0.5 }, { "gain": 2.0, "delay_s": 0.005 } ]'
grep -v "^feed = z 3.15" "$SRC/super2.ofd" > "$WORK/super_ga/super2.ofd"
# feed 数 (1) を超える 2 行目は warning + 無視 (結果は entry #1 のみで決まる)
mk_feeds "$SRC/super2.ofdx" "$WORK/super_ga/super2.ofdx" \
	'[ { "gain": 0.5 }, { "gain": 2.0, "delay_s": 0.005 } ]'
grep -v "^feed = z 0.55" "$SRC/super2.ofd" > "$WORK/super_gb/super2.ofd"
mk_feeds "$SRC/super2.ofdx" "$WORK/super_gb/super2.ofdx" \
	'[ { "gain": 2.0, "delay_s": 0.005 } ]'
sup_ok=1
for v in gab ga gb; do
	"$SOLVER" "$WORK/super_$v" > /dev/null 2>&1 || sup_ok=0
done
if [ "$sup_ok" = "1" ]; then
	for v in gab ga gb; do dump "$WORK/super_$v/rir.wav" > "$WORK/super_$v/rir.txt"; done
	# gain = 0.5 の RIR は (h) の feed #1 単独 RIR のちょうど 0.5 倍。
	# 算術上はビット等価 (2 の冪は丸めと可換) だが、od の 10 進ダンプが
	# float32 を約 7 桁に丸めるので、テキスト経由の観測限界は ~1e-7/標本。
	# 実測 ~2e-8。許容 1e-6 は表示丸めの上・float32 量子化 (~6e-8) の桁。
	paste "$WORK/super_ga/rir.txt" "$WORK/super_a/rir.txt" | awk -F'\t' \
		'{ dd = ($1 + 0) - 0.5 * ($2 + 0); e2 += dd * dd; r2 += ($1 + 0) * ($1 + 0) }
		END {
			rel = (r2 > 0) ? sqrt(e2 / r2) : 1;
			printf "%-26s L2 rel err=%.3e -> %s (<= 1e-6)\n", "fdtd gain=0.5 scaling", rel, (rel <= 1e-6) ? "OK" : "NG";
			exit (rel <= 1e-6) ? 0 : 1
		}' || status=1
	# 遅延 5 ms : feed #2 単独 (h) と比べ |p| ピークが 5 ms 移動する
	ib=$(awk '{ a = ($1 < 0) ? -$1 : $1; if (a > pk) { pk = a; nb = NR } } END { print nb }' "$WORK/super_b/rir.txt")
	ig=$(awk '{ a = ($1 < 0) ? -$1 : $1; if (a > pk) { pk = a; nb = NR } } END { print nb }' "$WORK/super_gb/rir.txt")
	fs_sup=$(awk 'BEGIN{x=343*sqrt(3)/(0.99*0.1); f=int(x); if (f<x) f++; print f}')
	chkabs "fdtd delay peak shift" \
		"$(awk -v a="$ib" -v b="$ig" -v fs="$fs_sup" 'BEGIN{printf "%.6f", (b-a)/fs}')" \
		0.005 "$(awk -v fs="$fs_sup" 'BEGIN{printf "%.6f", 2/fs}')" s
	# ゲイン・遅延つきの重ね合わせも線形 (長さが違うぶんは 0 詰め)
	paste "$WORK/super_gab/rir.txt" "$WORK/super_ga/rir.txt" "$WORK/super_gb/rir.txt" | awk -F'\t' \
		'{ dd = ($1 + 0) - (($2 + 0) + ($3 + 0)); e2 += dd * dd; r2 += ($1 + 0) * ($1 + 0) }
		END {
			rel = sqrt(e2 / r2);
			printf "%-26s L2 rel err=%.3e -> %s (<= 1e-5)\n", "fdtd gain/delay superpos", rel, (rel <= 1e-5) ? "OK" : "NG";
			exit (rel <= 1e-5) ? 0 : 1
		}' || status=1
	grep -Fq '"gain": 2' "$WORK/super_gab/metadata.json" \
		&& say_ok "fdtd sources gain listed" || say_ng "fdtd sources gain listed"
	grep -Fq '"delay_s": 0.005' "$WORK/super_gab/metadata.json" \
		&& say_ok "fdtd sources delay listed" || say_ng "fdtd sources delay listed"
	grep -q "warning: .ofdx acoustic.feeds has more entries" \
		"$WORK/super_ga/solver.log" \
		&& say_ok "fdtd extra feeds warning" || say_ng "fdtd extra feeds warning"
else
	say_ng "fdtd gain/delay superpos" " (solver failed)"
fi
# 範囲外の delay_s は既定値に落とさず非零終了 (数値を捏造しない)
rm -rf "$WORK/super_badd"; mkdir -p "$WORK/super_badd"
cp "$SRC/super2.ofd" "$WORK/super_badd/"
mk_feeds "$SRC/super2.ofdx" "$WORK/super_badd/super2.ofdx" '[ { "delay_s": 5 } ]'
if "$SOLVER" "$WORK/super_badd" > /dev/null 2> "$WORK/super_badd/stderr.log"; then
	say_ng "fdtd bad delay_s exit" " (should fail)"
elif grep -qi "delay_s" "$WORK/super_badd/stderr.log" && \
     [ ! -f "$WORK/super_badd/rir.wav" ]; then
	printf "%-26s -> OK (refused with the offending key)\n" "fdtd bad delay_s exit"
else
	say_ng "fdtd bad delay_s exit" " (no reason in stderr)"
fi

echo "--- (s) source directivity (.ofdx acoustic.feeds[].directivity / aim, ADR-0014)"
# D = a + (1-a) cos(theta) を「a 倍の単極 + 力の双極子」で実現する。期待値は
# 点モノポール + 点力双極子の自由音場の閉形式 (双極子の近接場項 1/(ikr) を
# 含む)。導出・配置・許容 (最大差 0.01) の根拠は directivity.ofd の先頭コメント。
# fd_dirpat <case dir> <a> <ux> <uy> <uz> : 6 受音点の |X(f)| r を #1 で
#   正規化した実測と、閉形式 |F_i|/|F_1| の最大差を出す
fd_dirpat() {
	for _k in 1 2 3 4 5 6; do
		if [ "$_k" = 1 ]; then dump "$1/rir.wav"; else dump "$1/rir_$_k.wav"; fi > "$1/p$_k.txt"
	done
	_t0=$(sed -n 's/.*"t0_s": \([0-9.eE+-]*\).*/\1/p' "$1/metadata.json")
	_sg=$(sed -n 's/.*"sigma_s": \([0-9.eE+-]*\).*/\1/p' "$1/metadata.json")
	_fs=$(sed -n 's/.*"sample_rate": \([0-9]*\).*/\1/p' "$1/metadata.json")
	paste "$1/p1.txt" "$1/p2.txt" "$1/p3.txt" "$1/p4.txt" "$1/p5.txt" "$1/p6.txt" |
	awk -v a="$2" -v ux="$3" -v uy="$4" -v uz="$5" -v t0="$_t0" -v sg="$_sg" \
	    -v fs="$_fs" -v pi="$PI" '
		BEGIN {
			c = 343.0; dx = 5.0; f = c / (40 * dx); w = 2 * pi * f; k = w / c;
			ul = sqrt(ux * ux + uy * uy + uz * uz);
			split("20 14 0 -14 -20 0", ox, " "); split("0 14 20 14 0 0", oy, " ");
			split("0 0 0 0 0 20", oz, " ");
			for (m = 1; m <= 6; m++) {
				r[m] = dx * sqrt(ox[m] * ox[m] + oy[m] * oy[m] + oz[m] * oz[m]);
				cs = dx * (ox[m] * ux + oy[m] * uy + oz[m] * uz) / (ul * r[m]);
				re = a + (1 - a) * cs; im = -(1 - a) * cs / (k * r[m]);
				F[m] = sqrt(re * re + im * im);
			}
		}
		{	t = NR / fs;   # 記録 n (1 始まり) は t = n dt
			for (m = 1; m <= 6; m++) {
				tc = t0 + r[m] / c;
				if (t > tc - 4 * sg && t < tc + 4 * sg) {
					xr[m] += $m * cos(w * t); xi[m] -= $m * sin(w * t)
				}
			} }
		END {
			ref = sqrt(xr[1] * xr[1] + xi[1] * xi[1]) * r[1]; mx = 0;
			for (m = 1; m <= 6; m++) {
				d = sqrt(xr[m] * xr[m] + xi[m] * xi[m]) * r[m] / ref - F[m] / F[1];
				if (d < 0) d = -d; if (d > mx) mx = d;
			}
			printf "%.6f", mx
		}'
}
# 到達時刻 : 受音点 $2 の波形が s'(t - r/c) になる時刻と r/c の差 [標本]。時間軸は
# metadata の first_sample_time_s から始まる。s' は t0 について偶関数で中心が負
# なので、-X(f) の位相がそのまま到達時刻 t0 + r/c になる
fd_arrival() {   # fd_arrival <case dir> <受音点の列ファイル> <r [m]>
	_t0=$(sed -n 's/.*"t0_s": \([0-9.eE+-]*\).*/\1/p' "$1/metadata.json")
	_sg=$(sed -n 's/.*"sigma_s": \([0-9.eE+-]*\).*/\1/p' "$1/metadata.json")
	_fs=$(sed -n 's/.*"sample_rate": \([0-9]*\).*/\1/p' "$1/metadata.json")
	_ts=$(sed -n 's/.*"first_sample_time_s": \([0-9.eE+-]*\).*/\1/p' "$1/metadata.json")
	awk -v t0="$_t0" -v sg="$_sg" -v fs="$_fs" -v ts="$_ts" -v r="$3" -v pi="$PI" '
		BEGIN { c = 343.0; w = 2 * pi * c / 200; tc = t0 + r / c }
		{ t = (NR - 1) / fs + ts
		  if (t > tc - 4 * sg && t < tc + 4 * sg) {
			xr -= $1 * cos(w * (t - tc)); xi += $1 * sin(w * (t - tc)) } }
		END { if (ts == "") ts = 0; printf "%.4f", -atan2(xi, xr) / w * fs }' "$1/p$2.txt"
}
run_case directivity directivity.ofd directivity.ofdx && {
	chkabs "fdtd figure8 pattern" "$(fd_dirpat "$WORK/directivity" 0 1 1 1)" 0 0.01 "(max diff)"
	grep -Fq '"directivity_a": 0, "aim": [0.5773502692, 0.5773502692, 0.5773502692]' \
		"$WORK/directivity/metadata.json" \
		&& say_ok "fdtd directivity metadata" || say_ng "fdtd directivity metadata"
}
# 変種 : バンド別の配列 [0.5, 0, ...] — 有効帯域 (fmax = 6.86 Hz) 内は 125 Hz
# だけなので a = 0.5 (カーディオイド) が正しい (不変条件 3b と同じバンド選択)。
# aim は長さ 2 で与える (向きだけが効く — 正規化を忘れると双極子が 2 倍。
# 8 の字の本体は #1 正規化で倍率が相殺されるので、この変種が番人)
rm -rf "$WORK/directivity_band"; mkdir -p "$WORK/directivity_band"
cp "$SRC/directivity.ofd" "$WORK/directivity_band/"
sed 's/"directivity": "figure8", "aim": \[1, 1, 1\]/"directivity": [0.5, 0, 0, 0, 0, 0], "aim": [2, 0, 0]/' \
	"$SRC/directivity.ofdx" > "$WORK/directivity_band/directivity.ofdx"
if "$SOLVER" "$WORK/directivity_band" > /dev/null 2>&1; then
	chkabs "fdtd in-band cardioid" "$(fd_dirpat "$WORK/directivity_band" 0.5 1 0 0)" 0 0.01 "(max diff)"
	# 真横 (#3、近接場の項が 0 で単極だけ) の到達時刻 = r/c。記録の添字を
	# そのまま時刻にすると -1.5 標本ずれる
	chkabs "fdtd arrival time" "$(fd_arrival "$WORK/directivity_band" 3 100)" 0 0.1 samples
else
	say_ng "fdtd in-band cardioid" " (solver failed)"
fi
# 無指向の明示 ("omni" と全バンド 1 の配列) は指定なしとビット一致 (後方互換)
rm -rf "$WORK/super_omni"; mkdir -p "$WORK/super_omni"
cp "$SRC/super2.ofd" "$WORK/super_omni/"
mk_feeds "$SRC/super2.ofdx" "$WORK/super_omni/super2.ofdx" \
	'[ { "directivity": "omni" }, { "directivity": [1, 1, 1, 1, 1, 1], "aim": [0, 0, 1] } ]'
if "$SOLVER" "$WORK/super_omni" > /dev/null 2>&1 && \
   cmp -s "$WORK/super_omni/rir.wav" "$WORK/super_ab/rir.wav"; then
	say_ok "fdtd explicit omni" " (rir.wav bit-identical to no directivity)"
else
	say_ng "fdtd explicit omni" " (rir.wav differs from no directivity)"
fi
# 音源ごとの指向性も線形 : 2 音源 (カーディオイド +x / 8 の字 +z) の同時発火 =
# それぞれ単独の和 ((h) と同じ判定、音源と指向性の対応づけの番人)
for v in dab da db; do rm -rf "$WORK/super_$v"; mkdir -p "$WORK/super_$v"; done
cp "$SRC/super2.ofd" "$WORK/super_dab/"
mk_feeds "$SRC/super2.ofdx" "$WORK/super_dab/super2.ofdx" \
	'[ { "directivity": "cardioid", "aim": [1, 0, 0] }, { "directivity": "figure8", "aim": [0, 0, 1] } ]'
grep -v "^feed = z 3.15" "$SRC/super2.ofd" > "$WORK/super_da/super2.ofd"
mk_feeds "$SRC/super2.ofdx" "$WORK/super_da/super2.ofdx" \
	'[ { "directivity": "cardioid", "aim": [1, 0, 0] } ]'
grep -v "^feed = z 0.55" "$SRC/super2.ofd" > "$WORK/super_db/super2.ofd"
mk_feeds "$SRC/super2.ofdx" "$WORK/super_db/super2.ofdx" \
	'[ { "directivity": "figure8", "aim": [0, 0, 1] } ]'
sup_ok=1
for v in dab da db; do
	"$SOLVER" "$WORK/super_$v" > /dev/null 2>&1 || sup_ok=0
done
if [ "$sup_ok" = "1" ]; then
	for v in dab da db; do dump "$WORK/super_$v/rir.wav" > "$WORK/super_$v/rir.txt"; done
	paste "$WORK/super_dab/rir.txt" "$WORK/super_da/rir.txt" "$WORK/super_db/rir.txt" | awk \
		'{ dd = $1 - ($2 + $3); e2 += dd * dd; r2 += $1 * $1 }
		END {
			rel = sqrt(e2 / r2);
			printf "%-26s L2 rel err=%.3e -> %s (<= 1e-5)\n", "fdtd directional superpos", rel, (rel <= 1e-5) ? "OK" : "NG";
			exit (rel <= 1e-5) ? 0 : 1
		}' || status=1
else
	say_ng "fdtd directional superpos" " (solver failed)"
fi
# 不正な指定は無指向に落とさず非零終了 (数値を捏造しない)
# dir_refuse <solver> <label> <case> <ofd> <ofdx> <feeds 配列> <stderr に要る語>
dir_refuse() {
	_dd="$WORK/$3"; rm -rf "$_dd"; mkdir -p "$_dd"
	cp "$SRC/$4" "$_dd/"
	mk_feeds "$SRC/$5" "$_dd/$5" "$6"
	if "$1" "$_dd" > /dev/null 2> "$_dd/stderr.log"; then
		say_ng "$2" " (should fail)"
	elif grep -qi "$7" "$_dd/stderr.log" && [ ! -f "$_dd/rir.wav" ]; then
		printf "%-26s -> OK (refused with the offending key)\n" "$2"
	else
		say_ng "$2" " (no reason in stderr)"
	fi
}
dir_refuse "$SOLVER" "fdtd directivity no aim" super_dnoaim super2.ofd super2.ofdx \
	'[ { "directivity": "cardioid" } ]' '"aim"'
dir_refuse "$SOLVER" "fdtd directivity bad name" super_dname super2.ofd super2.ofdx \
	'[ { "directivity": "shotgun", "aim": [1, 0, 0] } ]' 'directivity'
dir_refuse "$SOLVER" "fdtd directivity range" super_drange super2.ofd super2.ofdx \
	'[ { "directivity": [0.5, 1.5], "aim": [1, 0, 0] } ]' 'directivity'
dir_refuse "$SOLVER" "fdtd directivity aim len" super_daim super2.ofd super2.ofdx \
	'[ { "directivity": 0.5, "aim": [1, 0] } ]' 'aim'

###############################################################################
# ofdx_acoustic_ga (幾何音響、高域担当) の検証
#
# 振幅規約 : 自由音場の直接音が 1/(4 pi r)。離散 RIR ではこれを
# 「到達近傍の標本和 (= 単位標本利得)」として測る — 3 次ラグランジュ分数
# 遅延で置いているので標本和と 1 次モーメントが厳密に一致する。
# 時間原点 : t = 0 が音源発火時刻。標本 n の時刻は n/fs (fs = 48000 固定)。
###############################################################################
echo ""
echo "=== ofdx_acoustic_ga (geometric acoustics, high band) ==="

if [ ! -x "$GA_SOLVER" ] && [ ! -f "$GA_SOLVER" ]; then
	echo "*** ga solver not found: $GA_SOLVER" >&2
	status=1
fi

ga_run() {
	_name="$1"; shift
	_dir="$WORK/$_name"
	rm -rf "$_dir"
	mkdir -p "$_dir"
	for _f in "$@"; do cp "$SRC/$_f" "$_dir/"; done
	if "$GA_SOLVER" "$_dir" > "$_dir/stdout.log" 2> "$_dir/stderr.log"; then :; else
		echo "*** $_name: ga solver failed (see $_dir/stderr.log)" >&2
		status=1
		return 1
	fi
}

# ga_sum <wavのdumpファイル> <中心時刻[s]> <半幅[s]> : 窓内の標本和 (= 振幅)
ga_sum() {
	awk -v fs=48000 -v tc="$2" -v hw="$3" '
		{ t = (NR - 1) / fs; if (t > tc - hw && t < tc + hw) s += $1 }
		END { printf "%.10e", s }' "$1"
}
# ga_peak <dump> <中心時刻> <半幅> : 窓内で |p| が最大になる時刻 [s]
ga_peak() {
	awk -v fs=48000 -v tc="$2" -v hw="$3" '
		{ t = (NR - 1) / fs; a = ($1 < 0) ? -$1 : $1;
		  if (t > tc - hw && t < tc + hw && a > pk) { pk = a; tp = t } }
		END { printf "%.10e", tp }' "$1"
}
# ga_mag <dump> <周波数[Hz]> : その周波数の DFT 振幅
#   バンド重みはオクターブ中心を節点とする単位分割ハットなので、
#   f = バンド中心では他バンドが 0 になりそのバンドの利得だけが読める。
ga_mag() {
	awk -v fs=48000 -v f0="$2" -v pi="$PI" '
		{ s[NR-1] = $1; n = NR }
		END {
			w = 2 * pi * f0 / fs;
			for (i = 0; i < n; i++) { cr += s[i] * cos(w * i); ci -= s[i] * sin(w * i) }
			printf "%.10e", sqrt(cr * cr + ci * ci)
		}' "$1"
}
# ga_t60 <dump> <中心周波数> : バンドパス -> Schroeder 逆積分 ->
#   -5 .. -15 dB の最小二乗直線の傾きから T60 [s]。
#   バンドパスは RBJ の 2 次 (定 0 dB ピーク利得) を 2 段。Q = 2.5。
#   -25 dB まで使わない理由は ga_t60.ofd の先頭コメント参照
#   (鏡面直方体の減衰は指数関数の重ね合わせで対数軸に凸 = 後半が緩い)。
ga_t60() {
	awk -v fs=48000 -v f0="$2" -v Q=2.5 -v pi="$PI" '
		{ x[NR-1] = $1; n = NR }
		END {
			w0 = 2 * pi * f0 / fs; al = sin(w0) / (2 * Q); cw = cos(w0);
			b0 = al / (1 + al); b2 = -al / (1 + al);
			a1 = (-2 * cw) / (1 + al); a2 = (1 - al) / (1 + al);
			for (p = 0; p < 2; p++) {
				z1 = 0; z2 = 0; y1 = 0; y2 = 0;
				for (i = 0; i < n; i++) {
					v = x[i];
					y = b0 * v + b2 * z2 - a1 * y1 - a2 * y2;
					z2 = z1; z1 = v; y2 = y1; y1 = y; x[i] = y;
				}
			}
			s = 0;
			for (i = n - 1; i >= 0; i--) { s += x[i] * x[i]; S[i] = s }
			if (S[0] <= 0) { printf "-1"; exit }
			for (i = 0; i < n; i++) {
				db = 10 * log(S[i] / S[0]) / log(10);
				if (db <= -5 && db >= -15) {
					t = i / fs; sx += t; sy += db; sxx += t * t; sxy += t * db; m++
				}
			}
			if (m < 100) { printf "-1"; exit }
			slope = (m * sxy - sx * sy) / (m * sxx - sx * sx);
			printf "%.10e", -60 / slope
		}' "$1"
}

echo "--- (G) ga contract: free-field case (explicit input file name)"
d="$WORK/ga_freefield"
rm -rf "$d"; mkdir -p "$d"
cp "$SRC/ga_freefield.ofd" "$SRC/ga_freefield.ofdx" "$d/"
if "$GA_SOLVER" "$d" ga_freefield.ofd > "$d/stdout.log" 2> "$d/stderr.log"; then
	say_ok "ga_freefield run"
else
	say_ng "ga_freefield run" " (solver failed)"
fi
for f in rir.wav rir_near.wav rir_far.wav metadata.json metrics.json solver.log; do
	if [ -s "$d/$f" ]; then say_ok "ga exists: $f"; else say_ng "ga exists: $f" " (missing)"; fi
done
grep -q "normal end" "$d/solver.log" || { echo "*** no 'normal end' in ga solver.log" >&2; status=1; }
chk "ga metadata sample_rate" "$(grep '"sample_rate"' "$d/metadata.json" | tr -dc '0-9')" 48000 0
chk "ga metadata contract_ver" "$(grep '"contract_version"' "$d/metadata.json" | tr -dc '0-9')" 1 0
# 有効帯域の上端は 8 kHz バンドの上端 8000*sqrt(2) = 11313.7 Hz (ナイキスト未満)
chk "ga valid_band upper" \
	"$(sed -n 's/.*"valid_band_hz": \[[^,]*, \([0-9.e+-]*\)\].*/\1/p' "$d/metadata.json")" \
	"$(awk 'BEGIN{print 8000*sqrt(2)}')" 0.001
# 時間原点の規約 : t0_s = 0 (音源発火時刻)
grep -q '"t0_s": 0' "$d/metadata.json" && say_ok "ga time origin t0_s=0" \
	|| say_ng "ga time origin t0_s=0"
[ "$(tag4 "$d/rir.wav" 0)" = "RIFF" ] && [ "$(tag4 "$d/rir.wav" 8)" = "WAVE" ] \
	&& say_ok "ga wav RIFF/WAVE tags" || say_ng "ga wav RIFF/WAVE tags"
chk "ga wav format tag (float)" "$(u16 "$d/rir.wav" 20)" 3 0
chk "ga wav channels" "$(u16 "$d/rir.wav" 22)" 1 0
chk "ga wav bits" "$(u16 "$d/rir.wav" 34)" 32 0
chk "ga wav sample rate" "$(u32 "$d/rir.wav" 24)" 48000 0
size=$(wc -c < "$d/rir.wav" | tr -d ' \t')
chk "ga wav data size field" "$(u32 "$d/rir.wav" 40)" "$(awk -v s="$size" 'BEGIN{print s-44}')" 0
chk "ga wav riff size field" "$(u32 "$d/rir.wav" 4)" "$(awk -v s="$size" 'BEGIN{print s-8}')" 0
nprog=$(grep -c "progress" "$d/stdout.log" || true)
ngood=$(grep -Ec "^progress [0-9]+/[0-9]+$" "$d/stdout.log" || true)
if [ "$nprog" -ge 10 ] && [ "$nprog" = "$ngood" ]; then
	printf "%-26s -> OK (%d lines)\n" "ga progress format" "$nprog"
else
	printf "%-26s -> NG (progress=%s well-formed=%s)\n" "ga progress format" "$nprog" "$ngood" >&2
	status=1
fi

echo "--- (A) free field: direct sound t = r/c and amplitude 1/(4 pi r) (+-1%)"
# 導出は ga_freefield.ofd の先頭コメント。r = 10 m、c = 343 m/s。
dump "$d/rir.wav" > "$d/near.txt"
dump "$d/rir_far.wav" > "$d/far.txt"
t_dir=$(awk 'BEGIN{printf "%.10f", 10.0/343.0}')
chk "ga direct amplitude" "$(ga_sum "$d/near.txt" "$t_dir" 0.001)" \
	"$(awk -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*10.0)}')" 0.01
chk "ga direct arrival [s]" "$(ga_peak "$d/near.txt" "$t_dir" 0.001)" "$t_dir" 0.01

echo "--- (D) air absorption at 4 kHz over 100 m (ISO 9613-2 Table 2, +-0.5 dB)"
# 10 degC / 70 %RH / 101.325 kPa の 4 kHz は 32.8 dB/km = 0.0328 dB/m。
# 距離減衰 1/(4 pi r) を外した超過減衰 = a (r2 - r1) = 3.28 dB。
m1=$(ga_mag "$d/near.txt" 4000)
m2=$(ga_mag "$d/far.txt" 4000)
chkabs "ga air 4 kHz / 100 m" \
	"$(awk -v a="$m1" -v b="$m2" 'BEGIN{printf "%.6f", 20*log(a*10.0/(b*110.0))/log(10)}')" \
	3.28 0.5 dB

echo "--- (B) rigid floor: direct + 1st-order image, per-surface scattering (+-1%)"
# r0 = sqrt(32) = 5.65685425 m、r1 = sqrt(52) = 7.21110255 m (ga_floor.ofd 参照)。
# 床だけ面ごとの散乱係数 s = 0 を与えてある (室の既定は 0.5)。面ごとの指定が
# 効いていれば鏡面成分は減らず 1/(4 pi r) のまま — 下の (B2) と対になる判定。
ga_run ga_floor ga_floor.ofd ga_floor.ofdx && {
	d="$WORK/ga_floor"
	dump "$d/rir.wav" > "$d/rir.txt"
	for k in 0 1; do
		r=$(awk -v k=$k 'BEGIN{printf "%.10f", (k==0)?sqrt(32):sqrt(52)}')
		te=$(awk -v r="$r" 'BEGIN{printf "%.10f", r/343.0}')
		chk "ga floor #$k amplitude" "$(ga_sum "$d/rir.txt" "$te" 0.0015)" \
			"$(awk -v r="$r" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
		chk "ga floor #$k arrival [s]" "$(ga_peak "$d/rir.txt" "$te" 0.0015)" "$te" 0.01
	done
}

echo "--- (C) band T60 of a 10 m cube vs the Eyring formula (+-5%)"
# 期待値は ga_t60.ofd の先頭コメントの手計算 (Eyring + 空気吸収 4mV、
# 空気吸収係数は ISO 9613-2 Table 2 の 10 degC / 70 %RH の行)。
ga_run ga_t60 ga_t60.ofd ga_t60.ofdx && {
	d="$WORK/ga_t60"
	dump "$d/rir.wav" > "$d/rir.txt"
	chk "ga T60 500 Hz [s]"  "$(ga_t60 "$d/rir.txt" 500)"  2.4782 0.05
	chk "ga T60 4 kHz [s]"   "$(ga_t60 "$d/rir.txt" 4000)" 1.1942 0.05
}

echo "--- (E) lossless room (alpha = 0, air absorption off): no decay (< 0.5 dB)"
ga_run ga_lossless ga_lossless.ofd ga_lossless.ofdx && {
	d="$WORK/ga_lossless"
	dump "$d/rir.wav" > "$d/rir.txt"
	awk -v fs=48000 '
		{ t = (NR - 1) / fs; s = $1;
		  if (t >= 0.30 && t < 0.60) e1 += s * s;
		  else if (t >= 0.60 && t < 0.90) e2 += s * s }
		END {
			db = 10 * log(e1 / e2) / log(10); ad = (db < 0) ? -db : db;
			printf "%-26s decay=%.4f dB -> %s (<= 0.5 dB)\n", "ga lossless energy", db, (ad <= 0.5) ? "OK" : "NG";
			exit (ad <= 0.5) ? 0 : 1
		}' "$d/rir.txt" || status=1
}

echo "--- (G) occlusion by rigid obstacles + honest logs"
ga_run ga_pillar ga_pillar.ofd ga_pillar.ofdx && {
	d="$WORK/ga_pillar"
	grep -q "normal end" "$d/solver.log" && say_ok "ga_pillar normal end" \
		|| say_ng "ga_pillar normal end"
	grep -q "warning: 2 feeds" "$d/solver.log" && say_ok "ga multi-feed warning" \
		|| say_ng "ga multi-feed warning"
	# 円柱 (shape 11) は形状どおりの曲面として扱われる (AABB 近似ではない)
	grep -q "geometry #2 shape 11: exact curved solid" "$d/solver.log" \
		&& say_ok "ga exact curved-solid note" \
		|| say_ng "ga exact curved-solid note"
	# 受音点 #1 は衝立で直接音が遮られ、#2 は遮られない (導出は ga_pillar.ofd)
	dump "$d/rir.wav" > "$d/blocked.txt"
	dump "$d/rir_clear.wav" > "$d/clear.txt"
	tb=$(awk 'BEGIN{printf "%.10f", 8.0/343.0}')
	tc=$(awk 'BEGIN{printf "%.10f", sqrt(73.0)/343.0}')
	awk -v a="$(ga_sum "$d/blocked.txt" "$tb" 0.0008)" -v pi="$PI" 'BEGIN {
		ref = 1/(4*pi*8.0); r = (a < 0 ? -a : a) / ref;
		printf "%-26s |sum|/free-field=%.4f -> %s (< 0.05)\n", "ga occluded direct", r, (r < 0.05) ? "OK" : "NG";
		exit (r < 0.05) ? 0 : 1 }' || status=1
	chk "ga clear direct amplitude" "$(ga_sum "$d/clear.txt" "$tc" 0.0008)" \
		"$(awk -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*sqrt(73.0))}')" 0.01
	# 遮蔽で棄却した像の数が受音点 #1 でゼロでないこと (可視性判定が働いた証拠)
	grep -qE "point #1: image sources up to order 3 over [0-9]+ surfaces -> [0-9]+ visible, [1-9][0-9]* blocked" \
		"$d/solver.log" \
		&& say_ok "ga blocked-image count" \
		|| say_ng "ga blocked-image count" " (visibility test did not reject anything)"
}

echo "--- (H) early specular reflection off a rigid obstacle panel (+-1%)"
# 障害物 (geometry) 自身の低次鏡面反射が鏡像法に入っていること、および
# 反射点が有限面からはみ出す像は棄却されること。導出は ga_panel.ofd 参照。
ga_run ga_panel ga_panel.ofd ga_panel.ofdx && {
	d="$WORK/ga_panel"
	dump "$d/rir.wav" > "$d/under.txt"
	dump "$d/rir_beyond.wav" > "$d/beyond.txt"
	for k in 0 1; do
		r=$(awk -v k=$k 'BEGIN{printf "%.10f", (k==0)?sqrt(17.17):sqrt(77.65)}')
		te=$(awk -v r="$r" 'BEGIN{printf "%.10f", r/343.0}')
		chk "ga panel #$k amplitude" "$(ga_sum "$d/under.txt" "$te" 0.001)" \
			"$(awk -v r="$r" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
		chk "ga panel #$k arrival [s]" "$(ga_peak "$d/under.txt" "$te" 0.001)" "$te" 0.01
	done
	# 板の縁の外の受音点 : 直接音だけで、板反射の時刻には何も来ない
	rb=$(awk 'BEGIN{printf "%.10f", sqrt(145.17)}')
	tb=$(awk -v r="$rb" 'BEGIN{printf "%.10f", r/343.0}')
	chk "ga beyond direct" "$(ga_sum "$d/beyond.txt" "$tb" 0.001)" \
		"$(awk -v r="$rb" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
	tp=$(awk 'BEGIN{printf "%.10f", sqrt(144+0.81+60.84)/343.0}')
	awk -v a="$(ga_sum "$d/beyond.txt" "$tp" 0.001)" -v pi="$PI" 'BEGIN {
		ref = 1/(4*pi*sqrt(145.17)); r = (a < 0 ? -a : a) / ref;
		printf "%-26s |sum|/direct=%.4f -> %s (< 0.05, 反射点が板の外)\n",
			"ga off-panel rejected", r, (r < 0.05) ? "OK" : "NG";
		exit (r < 0.05) ? 0 : 1 }' || status=1
}

echo "--- (B2) per-surface scattering overrides the room default"
# 床だけ s = 0 (室の既定は 0.5)。既定値が使われてしまえば鏡面成分が
# sqrt(0.5) = 0.707 倍になり、上の (B) の振幅判定が ±1% を大きく外れる。
# もう一方の端 (床 s = 1 = 完全拡散) では床の鏡面像そのものが消える。
grep -q '"image_sources": 2' "$WORK/ga_floor/metadata.json" \
	&& say_ok "ga per-surface s=0" || say_ng "ga per-surface s=0" " (image_sources != 2)"
rm -rf "$WORK/ga_floor_s1"; mkdir -p "$WORK/ga_floor_s1"
cp "$SRC/ga_floor.ofd" "$WORK/ga_floor_s1/"
sed 's/"scattering": 0.0,/"scattering": 1.0,/' "$SRC/ga_floor.ofdx" \
	> "$WORK/ga_floor_s1/ga_floor.ofdx"
if "$GA_SOLVER" "$WORK/ga_floor_s1" > /dev/null 2>&1 && \
   grep -q '"image_sources": 1' "$WORK/ga_floor_s1/metadata.json"; then
	say_ok "ga per-surface s=1" " (完全拡散で床の鏡面像が消える)"
else
	say_ng "ga per-surface s=1" " (image_sources != 1)"
fi

echo "--- (I) angle-dependent absorption of a locally reacting floor (+-1%)"
# zeta は Paris の式 alpha_stat(zeta) = (8/zeta^2)[zeta+1-2ln(1+zeta)-1/(1+zeta)]
# を二分法で逆に解く (published な閉形式の独立実装)。導出は ga_angle.ofd 参照。
ga_zeta() { paris_zeta "$1"; }   # ga_zeta <alpha_stat> (実装は上部の共通ヘルパ)
ga_run ga_angle ga_angle.ofd ga_angle.ofdx && {
	d="$WORK/ga_angle"
	dump "$d/rir.wav" > "$d/rir.txt"
	r1=$(awk 'BEGIN{printf "%.10f", sqrt(457.94)}')
	t1=$(awk -v r="$r1" 'BEGIN{printf "%.10f", r/343.0}')
	ct=$(awk -v r="$r1" 'BEGIN{printf "%.10f", 7.5/r}')
	zeta=$(ga_zeta 0.30)
	chk "ga angle-dep R(theta)" "$(ga_sum "$d/rir.txt" "$t1" 0.001)" \
		"$(awk -v r="$r1" -v z="$zeta" -v ct="$ct" -v pi="$PI" \
		   'BEGIN{printf "%.10e", (z*ct - 1)/(z*ct + 1)/(4*pi*r)}')" 0.01
	# 同じ入力で角度依存を off にすると R = sqrt(1-alpha) (既定 = 従来動作)
	rm -rf "$WORK/ga_angle_off"; mkdir -p "$WORK/ga_angle_off"
	cp "$SRC/ga_angle.ofd" "$WORK/ga_angle_off/"
	sed 's/"angle_dependent_absorption": true/"angle_dependent_absorption": false/' \
		"$SRC/ga_angle.ofdx" > "$WORK/ga_angle_off/ga_angle.ofdx"
	if "$GA_SOLVER" "$WORK/ga_angle_off" > /dev/null 2>&1; then
		dump "$WORK/ga_angle_off/rir.wav" > "$WORK/ga_angle_off/rir.txt"
		chk "ga angle-indep sqrt(1-a)" \
			"$(ga_sum "$WORK/ga_angle_off/rir.txt" "$t1" 0.001)" \
			"$(awk -v r="$r1" -v pi="$PI" 'BEGIN{printf "%.10e", sqrt(0.7)/(4*pi*r)}')" 0.01
	else
		say_ng "ga angle-indep sqrt(1-a)" " (solver failed)"
	fi
	# 対称性 : 同じ切り替えを acoustic 直下 (FDTD 側と共有するキー) に書いても
	# 幾何音響は同じ壁で計算する — rir.wav がバイト一致。acoustic.ga 側の
	# 同名キーがあればそちらが勝つ (既存入力の後方互換) ことも同時に効いている。
	rm -rf "$WORK/ga_angle_top"; mkdir -p "$WORK/ga_angle_top"
	cp "$SRC/ga_angle.ofd" "$WORK/ga_angle_top/"
	sed -e 's/"scattering": 0.0,/"scattering": 0.0/' \
	    -e 's/"angle_dependent_absorption": true//' \
	    -e 's/"acoustic": {/"acoustic": { "angle_dependent_absorption": true,/' \
		"$SRC/ga_angle.ofdx" > "$WORK/ga_angle_top/ga_angle.ofdx"
	if "$GA_SOLVER" "$WORK/ga_angle_top" > /dev/null 2>&1 &&
	   cmp -s "$d/rir.wav" "$WORK/ga_angle_top/rir.wav"; then
		say_ok "ga angle-dep top-level key" " (acoustic 直下でもビット一致)"
	else
		say_ng "ga angle-dep top-level key"
	fi
}

echo "--- (J) per-obstacle material via acoustic.ga.obstacles (+-1%)"
# 同じ ga_panel の板に alpha = 0.36 を与えると 1 次板反射は
# sqrt(1-0.36) = 0.8 倍になる。吸音で失われたエネルギーは (散乱と違い)
# 戻らないので判定窓は無雑音のまま。導出は ga_panel.ofd の先頭コメント。
rm -rf "$WORK/ga_panel_mat"; mkdir -p "$WORK/ga_panel_mat"
cp "$SRC/ga_panel.ofd" "$WORK/ga_panel_mat/"
sed 's/"scattering": 0.0/"scattering": 0.0, "obstacles": [ { "geometry": 1, "alpha": [0.36, 0.36, 0.36, 0.36, 0.36, 0.36] } ]/' \
	"$SRC/ga_panel.ofdx" > "$WORK/ga_panel_mat/ga_panel.ofdx"
if "$GA_SOLVER" "$WORK/ga_panel_mat" > /dev/null 2>&1; then
	d="$WORK/ga_panel_mat"
	dump "$d/rir.wav" > "$d/under.txt"
	r1=$(awk 'BEGIN{printf "%.10f", sqrt(77.65)}')
	t1=$(awk -v r="$r1" 'BEGIN{printf "%.10f", r/343.0}')
	chk "ga obstacle alpha=0.36" "$(ga_sum "$d/under.txt" "$t1" 0.001)" \
		"$(awk -v r="$r1" -v pi="$PI" 'BEGIN{printf "%.10e", sqrt(1-0.36)/(4*pi*r)}')" 0.01
	r0=$(awk 'BEGIN{printf "%.10f", sqrt(17.17)}')
	t0d=$(awk -v r="$r0" 'BEGIN{printf "%.10f", r/343.0}')
	chk "ga obstacle direct intact" "$(ga_sum "$d/under.txt" "$t0d" 0.001)" \
		"$(awk -v r="$r0" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
else
	say_ng "ga obstacle material run" " (solver failed)"
fi
# 同じ材質を acoustic 直下 (FDTD と共有するキー) に書いても同じ板になる。
# 両方に書けば幾何音響専用の acoustic.ga.obstacles が勝つ (既存入力の互換)。
rm -rf "$WORK/ga_panel_top"; mkdir -p "$WORK/ga_panel_top"
cp "$SRC/ga_panel.ofd" "$WORK/ga_panel_top/"
sed 's/"acoustic": {/"acoustic": { "obstacles": [ { "geometry": 1, "alpha": [0.36, 0.36, 0.36, 0.36, 0.36, 0.36] } ],/' \
	"$SRC/ga_panel.ofdx" > "$WORK/ga_panel_top/ga_panel.ofdx"
if "$GA_SOLVER" "$WORK/ga_panel_top" > /dev/null 2>&1 &&
   cmp -s "$WORK/ga_panel_mat/rir.wav" "$WORK/ga_panel_top/rir.wav"; then
	say_ok "ga obstacle top-level key" " (acoustic 直下でもビット一致)"
else
	say_ng "ga obstacle top-level key"
fi
rm -rf "$WORK/ga_panel_both"; mkdir -p "$WORK/ga_panel_both"
cp "$SRC/ga_panel.ofd" "$WORK/ga_panel_both/"
sed -e 's/"acoustic": {/"acoustic": { "obstacles": [ { "geometry": 1, "alpha": [0.9, 0.9, 0.9, 0.9, 0.9, 0.9] } ],/' \
    -e 's/"scattering": 0.0/"scattering": 0.0, "obstacles": [ { "geometry": 1, "alpha": [0.36, 0.36, 0.36, 0.36, 0.36, 0.36] } ]/' \
	"$SRC/ga_panel.ofdx" > "$WORK/ga_panel_both/ga_panel.ofdx"
if "$GA_SOLVER" "$WORK/ga_panel_both" > /dev/null 2>&1 &&
   cmp -s "$WORK/ga_panel_mat/rir.wav" "$WORK/ga_panel_both/rir.wav"; then
	say_ok "ga obstacle ga-level wins" " (acoustic.ga.obstacles が優先)"
else
	say_ng "ga obstacle ga-level wins"
fi
# 板の散乱係数 = 1 (alpha 省略 = 剛体のまま) -> 板の鏡面像が拡散に回って
# 消える (受音点 #1 の image_sources が 2 -> 1。#2 はもともと 1)。
rm -rf "$WORK/ga_panel_s1"; mkdir -p "$WORK/ga_panel_s1"
cp "$SRC/ga_panel.ofd" "$WORK/ga_panel_s1/"
sed 's/"scattering": 0.0/"scattering": 0.0, "obstacles": [ { "geometry": 1, "scattering": 1.0 } ]/' \
	"$SRC/ga_panel.ofdx" > "$WORK/ga_panel_s1/ga_panel.ofdx"
if "$GA_SOLVER" "$WORK/ga_panel_s1" > /dev/null 2>&1 && \
   ! grep -q '"image_sources": 2,' "$WORK/ga_panel_s1/metadata.json"; then
	say_ok "ga obstacle scattering=1" " (板の鏡面像が消える)"
else
	say_ng "ga obstacle scattering=1" " (panel image should vanish)"
fi
# 存在しない geometry を指す行は非零終了 (黙って無視しない)
rm -rf "$WORK/ga_badobs"; mkdir -p "$WORK/ga_badobs"
cp "$SRC/ga_panel.ofd" "$WORK/ga_badobs/"
sed 's/"scattering": 0.0/"scattering": 0.0, "obstacles": [ { "geometry": 9 } ]/' \
	"$SRC/ga_panel.ofdx" > "$WORK/ga_badobs/ga_panel.ofdx"
if "$GA_SOLVER" "$WORK/ga_badobs" > /dev/null 2> "$WORK/ga_badobs/stderr.log"; then
	say_ng "ga bad obstacle index" " (should fail)"
elif grep -qi "geometry" "$WORK/ga_badobs/stderr.log"; then
	printf "%-26s -> OK (refused with the reason)\n" "ga bad obstacle index"
else
	say_ng "ga bad obstacle index" " (no reason in stderr)"
fi

echo "--- (K) multi-source: two feeds, two closed-form arrivals (+-1%)"
# 契約 (OpenFDTD-X ADR-0010) : multi_source で全 feed が強度 1・t = 0 で
# 同時発火し、rir.wav は重ね合わせ。導出は ga_two.ofd の先頭コメント。
ga_run ga_two ga_two.ofd ga_two.ofdx && {
	d="$WORK/ga_two"
	dump "$d/rir.wav" > "$d/rir.txt"
	for k in 1 2; do
		r=$(awk -v k=$k 'BEGIN{print (k==1)?10.0:20.0}')
		te=$(awk -v r="$r" 'BEGIN{printf "%.10f", r/343.0}')
		chk "ga two-src #$k amplitude" "$(ga_sum "$d/rir.txt" "$te" 0.001)" \
			"$(awk -v r="$r" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
		chk "ga two-src #$k arrival" "$(ga_peak "$d/rir.txt" "$te" 0.001)" "$te" 0.01
	done
	grep -q '"multi_source": true' "$d/metadata.json" \
		&& say_ok "ga multi_source metadata" || say_ng "ga multi_source metadata"
	grep -Fq '"pos_m": [35, 10, 10]' "$d/metadata.json" \
		&& say_ok "ga sources listed" || say_ng "ga sources listed"
}
# 既定 (multi_source なし) は feed #1 のみ + warning (後方互換)
rm -rf "$WORK/ga_two_def"; mkdir -p "$WORK/ga_two_def"
cp "$SRC/ga_two.ofd" "$WORK/ga_two_def/"
sed '/"multi_source"/d' "$SRC/ga_two.ofdx" > "$WORK/ga_two_def/ga_two.ofdx"
if "$GA_SOLVER" "$WORK/ga_two_def" > /dev/null 2>&1; then
	grep -q "warning: 2 feeds" "$WORK/ga_two_def/solver.log" \
		&& say_ok "ga default single-source" " (warning)" \
		|| say_ng "ga default single-source" " (no warning)"
	dump "$WORK/ga_two_def/rir.wav" > "$WORK/ga_two_def/rir.txt"
	t2=$(awk 'BEGIN{printf "%.10f", 20.0/343.0}')
	awk -v a="$(ga_sum "$WORK/ga_two_def/rir.txt" "$t2" 0.001)" -v pi="$PI" 'BEGIN {
		ref = 1/(4*pi*20.0); rr = (a < 0 ? -a : a) / ref;
		printf "%-26s |sum|/would-be=%.4f -> %s (< 0.05, feed #2 不使用)\n", "ga default no 2nd arrival", rr, (rr < 0.05) ? "OK" : "NG";
		exit (rr < 0.05) ? 0 : 1 }' || status=1
else
	say_ng "ga default single-source" " (solver failed)"
fi
# multi_source では全音源が室内になければならない (室外は非零終了)
rm -rf "$WORK/ga_two_out"; mkdir -p "$WORK/ga_two_out"
sed 's/^feed = z 35.0/feed = z 150.0/' "$SRC/ga_two.ofd" > "$WORK/ga_two_out/ga_two.ofd"
cp "$SRC/ga_two.ofdx" "$WORK/ga_two_out/"
if "$GA_SOLVER" "$WORK/ga_two_out" > /dev/null 2> "$WORK/ga_two_out/stderr.log"; then
	say_ng "ga multi-src outside exit" " (should fail)"
elif grep -qi "feed #2" "$WORK/ga_two_out/stderr.log"; then
	printf "%-26s -> OK (feed #2 を指して拒否)\n" "ga multi-src outside exit"
else
	say_ng "ga multi-src outside exit" " (no feed # in stderr)"
fi

echo "--- (K2) per-feed gain/delay (.ofdx acoustic.feeds, ADR-0010 Decision 7)"
# 音源 i は t = delay_i に強度 gain_i で発火する。同じ ga_two の 2 音源に
# gain 0.5 / 2.0 と delay 0 / 5 ms を与えると、直接音の閉形式が
#   #1 : A = 0.5/(4 pi 10) = 3.978874e-3、t = 10/343 = 29.15 ms
#   #2 : A = 2.0/(4 pi 20) = 7.957747e-3、t = 5 ms + 20/343 = 63.31 ms
# になる (導出は ga_two.ofd の先頭コメント + ゲイン・遅延の定義そのもの)。
rm -rf "$WORK/ga_two_gd"; mkdir -p "$WORK/ga_two_gd"
cp "$SRC/ga_two.ofd" "$WORK/ga_two_gd/"
mk_feeds "$SRC/ga_two.ofdx" "$WORK/ga_two_gd/ga_two.ofdx" \
	'[ { "gain": 0.5 }, { "gain": 2.0, "delay_s": 0.005 } ]'
if "$GA_SOLVER" "$WORK/ga_two_gd" > /dev/null 2>&1; then
	d="$WORK/ga_two_gd"
	dump "$d/rir.wav" > "$d/rir.txt"
	t1=$(awk 'BEGIN{printf "%.10f", 10.0/343.0}')
	t2=$(awk 'BEGIN{printf "%.10f", 0.005 + 20.0/343.0}')
	chk "ga gain #1 amplitude" "$(ga_sum "$d/rir.txt" "$t1" 0.001)" \
		"$(awk -v pi="$PI" 'BEGIN{printf "%.10e", 0.5/(4*pi*10.0)}')" 0.01
	chk "ga gain #1 arrival" "$(ga_peak "$d/rir.txt" "$t1" 0.001)" "$t1" 0.01
	chk "ga gain #2 amplitude" "$(ga_sum "$d/rir.txt" "$t2" 0.001)" \
		"$(awk -v pi="$PI" 'BEGIN{printf "%.10e", 2.0/(4*pi*20.0)}')" 0.01
	chk "ga delay #2 arrival" "$(ga_peak "$d/rir.txt" "$t2" 0.001)" "$t2" 0.01
	grep -Fq '"gain": 2' "$d/metadata.json" \
		&& say_ok "ga sources gain listed" || say_ng "ga sources gain listed"
	grep -Fq '"delay_s": 0.005' "$d/metadata.json" \
		&& say_ok "ga sources delay listed" || say_ng "ga sources delay listed"
else
	say_ng "ga gain/delay run" " (solver failed)"
fi
# multi_source なしでも entry #1 は feed #1 に効く (発火集合へ一様に適用)
rm -rf "$WORK/ga_one_gd"; mkdir -p "$WORK/ga_one_gd"
cp "$SRC/ga_two.ofd" "$WORK/ga_one_gd/"
sed 's/"multi_source": true,/"feeds": [ { "gain": 0.5 } ],/' \
	"$SRC/ga_two.ofdx" > "$WORK/ga_one_gd/ga_two.ofdx"
if "$GA_SOLVER" "$WORK/ga_one_gd" > /dev/null 2>&1; then
	dump "$WORK/ga_one_gd/rir.wav" > "$WORK/ga_one_gd/rir.txt"
	t1=$(awk 'BEGIN{printf "%.10f", 10.0/343.0}')
	chk "ga single-src gain" "$(ga_sum "$WORK/ga_one_gd/rir.txt" "$t1" 0.001)" \
		"$(awk -v pi="$PI" 'BEGIN{printf "%.10e", 0.5/(4*pi*10.0)}')" 0.01
else
	say_ng "ga single-src gain" " (solver failed)"
fi
# 範囲外は既定値に落とさず非零終了 (数値を捏造しない) : gain と delay_s
rm -rf "$WORK/ga_badgain"; mkdir -p "$WORK/ga_badgain"
cp "$SRC/ga_two.ofd" "$WORK/ga_badgain/"
mk_feeds "$SRC/ga_two.ofdx" "$WORK/ga_badgain/ga_two.ofdx" '[ { "gain": 2000 } ]'
if "$GA_SOLVER" "$WORK/ga_badgain" > /dev/null 2> "$WORK/ga_badgain/stderr.log"; then
	say_ng "ga bad gain exit" " (should fail)"
elif grep -qi "gain" "$WORK/ga_badgain/stderr.log" && \
     [ ! -f "$WORK/ga_badgain/rir.wav" ]; then
	printf "%-26s -> OK (refused with the offending key)\n" "ga bad gain exit"
else
	say_ng "ga bad gain exit" " (no reason in stderr)"
fi
rm -rf "$WORK/ga_baddelay"; mkdir -p "$WORK/ga_baddelay"
cp "$SRC/ga_two.ofd" "$WORK/ga_baddelay/"
mk_feeds "$SRC/ga_two.ofdx" "$WORK/ga_baddelay/ga_two.ofdx" '[ { "delay_s": -0.001 } ]'
if "$GA_SOLVER" "$WORK/ga_baddelay" > /dev/null 2> "$WORK/ga_baddelay/stderr.log"; then
	say_ng "ga bad delay_s exit" " (should fail)"
elif grep -qi "delay_s" "$WORK/ga_baddelay/stderr.log" && \
     [ ! -f "$WORK/ga_baddelay/rir.wav" ]; then
	printf "%-26s -> OK (refused with the offending key)\n" "ga bad delay_s exit"
else
	say_ng "ga bad delay_s exit" " (no reason in stderr)"
fi

echo "--- (L) band-dependent scattering (scattering as an array, +-1%)"
# 散乱係数はバンド別に与えられる (数値 = 全バンド同値は従来どおり)。
# 抽選は面ごとの基準確率 (バンド平均) で 1 回、バンド別はエネルギーの
# 重み付けで実現するので、s_b = 0 のバンドは鏡面成分が一切減らず拡散も
# 一切混ざらない。判定はそのバンドの中心周波数の DFT (バンド重みは単位分割
# ハットなので中心では他バンドが漏れない) を 2 発の閉形式
#   |X(f)| = sqrt(A0^2 + A1^2 + 2 A0 A1 cos(2 pi f (r1-r0)/c))
# と突き合わせる (空気吸収は off、導出は ga_floor.ofd / ga_panel.ofd)。
# バンド平均に潰す誤実装は 4 kHz で -19%、配列を無視して室既定 0.5 に
# 落とす誤実装は -13% ずれるので ±1% が鋭い判定になる。
ga_cf2() {   # ga_cf2 <r0> <r1> <f> : 2 発の DFT 閉形式
	awk -v r0="$1" -v r1="$2" -v f="$3" -v pi="$PI" 'BEGIN {
		c = 343.0; A0 = 1/(4*pi*r0); A1 = 1/(4*pi*r1);
		ph = 2*pi*f*(r1 - r0)/c;
		printf "%.10e", sqrt(A0*A0 + A1*A1 + 2*A0*A1*cos(ph)) }'
}
# (L1) absorption 行の配列 : 床 s = [1,1,1,1,1,0] -> 4 kHz バンドだけ鏡面が残る
rm -rf "$WORK/ga_bscat"; mkdir -p "$WORK/ga_bscat"
cp "$SRC/ga_floor.ofd" "$WORK/ga_bscat/"
cat > "$WORK/ga_bscat/ga_floor.ofdx" <<'EOF'
{
  "schemaVersion": "1.0",
  "acoustic": {
    "absorption": [
      { "enabled": true, "role": 4, "alpha": [0, 0, 0, 0, 0, 0], "scattering": [1, 1, 1, 1, 1, 0] },
      { "enabled": true, "role": 1, "alpha": [1, 1, 1, 1, 1, 1] },
      { "enabled": true, "role": 2, "alpha": [1, 1, 1, 1, 1, 1] },
      { "enabled": true, "role": 3, "alpha": [1, 1, 1, 1, 1, 1] }
    ],
    "ga": { "image_order": 2, "rays": 2000, "scattering": 0.5, "air_absorption": false }
  }
}
EOF
r0f=$(awk 'BEGIN{printf "%.10f", sqrt(32)}')
r1f=$(awk 'BEGIN{printf "%.10f", sqrt(52)}')
if "$GA_SOLVER" "$WORK/ga_bscat" > /dev/null 2>&1; then
	d="$WORK/ga_bscat"
	dump "$d/rir.wav" > "$d/rir.txt"
	chk "ga band-scat 4 kHz clean" "$(ga_mag "$d/rir.txt" 4000)" \
		"$(ga_cf2 "$r0f" "$r1f" 4000)" 0.01
	grep -q '"image_sources": 2' "$d/metadata.json" \
		&& say_ok "ga band-scat image kept" || say_ng "ga band-scat image kept" \
		" (どこかのバンドが s < 1 なら像は残る)"
	# metadata : 既存キーはバンド平均 (床 = 5/7)、実値は _bands 追加キー
	if grep -q '"scattering_walls_bands"' "$d/metadata.json" && \
	   grep -q '0.7142857143' "$d/metadata.json"; then
		say_ok "ga band-scat metadata"
	else
		say_ng "ga band-scat metadata" " (mean + _bands keys expected)"
	fi
else
	say_ng "ga band-scat 4 kHz clean" " (solver failed)"
fi
# (L1') 反対側の端 : 床 s = [0,0,0,0,0,1] -> 500 Hz バンドは鏡面が全く減らない
rm -rf "$WORK/ga_bscat_lo"; mkdir -p "$WORK/ga_bscat_lo"
cp "$SRC/ga_floor.ofd" "$WORK/ga_bscat_lo/"
sed 's/"scattering": \[1, 1, 1, 1, 1, 0\]/"scattering": [0, 0, 0, 0, 0, 1]/' \
	"$WORK/ga_bscat/ga_floor.ofdx" > "$WORK/ga_bscat_lo/ga_floor.ofdx"
if "$GA_SOLVER" "$WORK/ga_bscat_lo" > /dev/null 2>&1; then
	dump "$WORK/ga_bscat_lo/rir.wav" > "$WORK/ga_bscat_lo/rir.txt"
	chk "ga band-scat 500 Hz clean" "$(ga_mag "$WORK/ga_bscat_lo/rir.txt" 500)" \
		"$(ga_cf2 "$r0f" "$r1f" 500)" 0.01
else
	say_ng "ga band-scat 500 Hz clean" " (solver failed)"
fi
# (L2) 室既定 (acoustic.ga.scattering) の配列 : 床行に scattering 無し ->
# 既定の配列が床に効く (期待値は L1 と同じ閉形式)
rm -rf "$WORK/ga_bscat_def"; mkdir -p "$WORK/ga_bscat_def"
cp "$SRC/ga_floor.ofd" "$WORK/ga_bscat_def/"
cat > "$WORK/ga_bscat_def/ga_floor.ofdx" <<'EOF'
{
  "schemaVersion": "1.0",
  "acoustic": {
    "absorption": [
      { "enabled": true, "role": 4, "alpha": [0, 0, 0, 0, 0, 0] },
      { "enabled": true, "role": 1, "alpha": [1, 1, 1, 1, 1, 1] },
      { "enabled": true, "role": 2, "alpha": [1, 1, 1, 1, 1, 1] },
      { "enabled": true, "role": 3, "alpha": [1, 1, 1, 1, 1, 1] }
    ],
    "ga": { "image_order": 2, "rays": 2000, "scattering": [1, 1, 1, 1, 1, 0], "air_absorption": false }
  }
}
EOF
if "$GA_SOLVER" "$WORK/ga_bscat_def" > /dev/null 2>&1; then
	dump "$WORK/ga_bscat_def/rir.wav" > "$WORK/ga_bscat_def/rir.txt"
	chk "ga band-scat room default" "$(ga_mag "$WORK/ga_bscat_def/rir.txt" 4000)" \
		"$(ga_cf2 "$r0f" "$r1f" 4000)" 0.01
else
	say_ng "ga band-scat room default" " (solver failed)"
fi
# (L3) obstacles 行の配列 : ga_panel の板 s = [1,1,1,1,0,0] -> 2 kHz が清浄
rm -rf "$WORK/ga_bscat_obs"; mkdir -p "$WORK/ga_bscat_obs"
cp "$SRC/ga_panel.ofd" "$WORK/ga_bscat_obs/"
sed 's/"scattering": 0.0/"scattering": 0.0, "air_absorption": false, "obstacles": [ { "geometry": 1, "scattering": [1, 1, 1, 1, 0, 0] } ]/' \
	"$SRC/ga_panel.ofdx" > "$WORK/ga_bscat_obs/ga_panel.ofdx"
if "$GA_SOLVER" "$WORK/ga_bscat_obs" > /dev/null 2>&1; then
	dump "$WORK/ga_bscat_obs/rir.wav" > "$WORK/ga_bscat_obs/rir.txt"
	r0p=$(awk 'BEGIN{printf "%.10f", sqrt(17.17)}')
	r1p=$(awk 'BEGIN{printf "%.10f", sqrt(77.65)}')
	chk "ga band-scat obstacle" "$(ga_mag "$WORK/ga_bscat_obs/rir.txt" 2000)" \
		"$(ga_cf2 "$r0p" "$r1p" 2000)" 0.01
else
	say_ng "ga band-scat obstacle" " (solver failed)"
fi
# 範囲外の配列値は既定値に落とさず非零終了 (数値を捏造しない)
rm -rf "$WORK/ga_bscat_bad"; mkdir -p "$WORK/ga_bscat_bad"
cp "$SRC/ga_floor.ofd" "$WORK/ga_bscat_bad/"
sed 's/"scattering": \[1, 1, 1, 1, 1, 0\]/"scattering": [0, 1.5]/' \
	"$WORK/ga_bscat/ga_floor.ofdx" > "$WORK/ga_bscat_bad/ga_floor.ofdx"
if "$GA_SOLVER" "$WORK/ga_bscat_bad" > /dev/null 2> "$WORK/ga_bscat_bad/stderr.log"; then
	say_ng "ga band-scat bad value" " (should fail)"
elif grep -qi "scattering" "$WORK/ga_bscat_bad/stderr.log" && \
     [ ! -f "$WORK/ga_bscat_bad/rir.wav" ]; then
	printf "%-26s -> OK (refused with the offending key)\n" "ga band-scat bad value"
else
	say_ng "ga band-scat bad value" " (no reason in stderr)"
fi

echo "--- (M) source directivity (.ofdx acoustic.feeds[].directivity / aim, ADR-0014)"
# D_b = a_b + (1-a_b) cos(theta) をバンド別に。直接音・鏡像は振幅に D_b、
# レイはエネルギーに D_b^2。導出・配置・許容の根拠は ga_directivity.ofd の
# 先頭コメント。バンド中心の DFT から遅延の位相を戻した実部 x 4 pi r が
# 符号つきの D_b(theta) になる。
ga_run ga_directivity ga_directivity.ofd ga_directivity.ofdx && {
	d="$WORK/ga_directivity"
	for v in on_axis side rear top deg45 deg135; do dump "$d/rir_$v.wav" > "$d/$v.txt"; done
	ga_dirpat() {   # ga_dirpat <f> <a> <ratio(0|1)> : 6 受音点の最大差
		paste "$d/on_axis.txt" "$d/side.txt" "$d/rear.txt" "$d/top.txt" \
		      "$d/deg45.txt" "$d/deg135.txt" |
		awk -v f0="$1" -v a="$2" -v rt="$3" -v pi="$PI" '
			BEGIN {
				split("7 7 -7 0 10 -10", ox, " "); split("7 -7 -7 0 0 0", oy, " ");
				split("0 0 0 10 0 0", oz, " "); w = 2 * pi * f0 / 48000;
				for (m = 1; m <= 6; m++) {
					r[m] = sqrt(ox[m] * ox[m] + oy[m] * oy[m] + oz[m] * oz[m]);
					E[m] = a + (1 - a) * (ox[m] + oy[m]) / (sqrt(2) * r[m]);
				}
			}
			{ n = NR - 1; for (m = 1; m <= 6; m++) {
				xr[m] += $m * cos(w * n); xi[m] -= $m * sin(w * n) } }
			END {
				for (m = 1; m <= 6; m++) {
					ph = 2 * pi * f0 * r[m] / 343.0;
					D[m] = (xr[m] * cos(ph) - xi[m] * sin(ph)) * 4 * pi * r[m];
				}
				for (m = 1; m <= 6; m++) {
					v = rt ? D[m] / D[1] : D[m];
					dd = v - E[m]; if (dd < 0) dd = -dd; if (dd > mx) mx = dd;
				}
				printf "%.6f", mx
			}'
	}
	chkabs "ga dir 125 Hz omni"       "$(ga_dirpat 125 1 0)"    0 0.01 "(max diff)"
	chkabs "ga dir 1 kHz cardioid"    "$(ga_dirpat 1000 0.5 0)" 0 0.01 "(max diff)"
	chkabs "ga dir 4 kHz figure8"     "$(ga_dirpat 4000 0 0)"   0 0.01 "(max diff)"
	chkabs "ga dir 8 kHz extrapolate" "$(ga_dirpat 8000 0 1)"   0 0.01 "(max diff)"
	grep -Fq '"directivity": [1, 1, 0.5, 0.5, 0, 0, 0], "aim": [0.7071067812, 0.7071067812, 0]' \
		"$d/metadata.json" \
		&& say_ok "ga directivity metadata" || say_ng "ga directivity metadata"
}
# 残響エネルギー : 無損失室の後期窓 [0.3, 0.9) s の平均自乗圧は総放射パワー
# (D^2 の球面平均 a^2 + (1-a)^2/3) に比例 — 無指向 (E) との比
# カーディオイド 1/3、ハイパーカーディオイド (斜め向き) 1/4、±3%
for v in card:cardioid:0,0,1:0.3333333333 hyper:hypercardioid:1,2,3:0.25; do
	nm=${v%%:*}; rest=${v#*:}; pat=${rest%%:*}; rest=${rest#*:}
	aim=${rest%%:*}; ex=${rest#*:}
	dd="$WORK/ga_lossless_$nm"; rm -rf "$dd"; mkdir -p "$dd"
	cp "$SRC/ga_lossless.ofd" "$dd/"
	sed "s/\"acoustic\": {/\"acoustic\": { \"feeds\": [ { \"directivity\": \"$pat\", \"aim\": [$aim] } ],/" \
		"$SRC/ga_lossless.ofdx" > "$dd/ga_lossless.ofdx"
	if "$GA_SOLVER" "$dd" > /dev/null 2>&1; then
		dump "$dd/rir.wav" > "$dd/rir.txt"
		chk "ga $pat power" "$(paste "$dd/rir.txt" "$WORK/ga_lossless/rir.txt" | awk '
			{ t = (NR - 1) / 48000;
			  if (t >= 0.30 && t < 0.90) { e1 += $1 * $1; e0 += $2 * $2 } }
			END { printf "%.10f", e1 / e0 }')" "$ex" 0.03
	else
		say_ng "ga $pat power" " (solver failed)"
	fi
done
# レイ側の音源ごとの対応づけ : ga_lossless に 2 個目の音源 (6.5, 1.5, 4.0) を
# 足し、無指向 + カーディオイドで同時発火。後期のエネルギーは音源ごとの
# 総パワーの和なので、単一無指向 (E) との比は 1 + 1/3 = 4/3 (無損失室の
# 後期エネルギー密度は音源位置によらない — 2 個目の位置差は統計の 1% 程度)
dd="$WORK/ga_lossless_two"; rm -rf "$dd"; mkdir -p "$dd"
sed 's/^feed = z 2.0 2.0 2.0 1.0 0.0 50.0/&\
feed = z 6.5 1.5 4.0 1.0 0.0 50.0/' "$SRC/ga_lossless.ofd" > "$dd/ga_lossless.ofd"
sed 's/"acoustic": {/"acoustic": { "multi_source": true, "feeds": [ { "directivity": "omni" }, { "directivity": "cardioid", "aim": [0, 1, 0] } ],/' \
	"$SRC/ga_lossless.ofdx" > "$dd/ga_lossless.ofdx"
if "$GA_SOLVER" "$dd" > /dev/null 2>&1; then
	dump "$dd/rir.wav" > "$dd/rir.txt"
	chk "ga two-src ray power" "$(paste "$dd/rir.txt" "$WORK/ga_lossless/rir.txt" | awk '
		{ t = (NR - 1) / 48000;
		  if (t >= 0.30 && t < 0.90) { e1 += $1 * $1; e0 += $2 * $2 } }
		END { printf "%.10f", e1 / e0 }')" 1.3333333333 0.03
else
	say_ng "ga two-src ray power" " (solver failed)"
fi
# 音源ごとの対応づけ : ga_two の 2 音源に 8 の字 (aim -x、受音点は真後ろ =
# 極性反転 -1) とハイパーカーディオイド (aim +y、受音点は真横 = a = 1/4) —
# 閉形式は #1 : -1/(4 pi 10)、#2 : 0.25/(4 pi 20) (全バンド同じ a なので
# 標本和で読める。取り違えると #1 が 0.25、#2 が 1 になる)
rm -rf "$WORK/ga_two_dir"; mkdir -p "$WORK/ga_two_dir"
cp "$SRC/ga_two.ofd" "$WORK/ga_two_dir/"
mk_feeds "$SRC/ga_two.ofdx" "$WORK/ga_two_dir/ga_two.ofdx" \
	'[ { "directivity": "figure8", "aim": [-1, 0, 0] }, { "directivity": "hypercardioid", "aim": [0, 1, 0] } ]'
if "$GA_SOLVER" "$WORK/ga_two_dir" > /dev/null 2>&1; then
	dump "$WORK/ga_two_dir/rir.wav" > "$WORK/ga_two_dir/rir.txt"
	t1=$(awk 'BEGIN{printf "%.10f", 10.0/343.0}')
	t2=$(awk 'BEGIN{printf "%.10f", 20.0/343.0}')
	chk "ga dir #1 figure8 rear" "$(ga_sum "$WORK/ga_two_dir/rir.txt" "$t1" 0.001)" \
		"$(awk -v pi="$PI" 'BEGIN{printf "%.10e", -1/(4*pi*10.0)}')" 0.01
	chk "ga dir #2 hyper side" "$(ga_sum "$WORK/ga_two_dir/rir.txt" "$t2" 0.001)" \
		"$(awk -v pi="$PI" 'BEGIN{printf "%.10e", 0.25/(4*pi*20.0)}')" 0.01
else
	say_ng "ga dir two-source" " (solver failed)"
fi
# 無指向の明示は指定なしとビット一致 (後方互換)
rm -rf "$WORK/ga_omni"; mkdir -p "$WORK/ga_omni"
cp "$SRC/ga_two.ofd" "$WORK/ga_omni/"
mk_feeds "$SRC/ga_two.ofdx" "$WORK/ga_omni/ga_two.ofdx" \
	'[ { "directivity": "omni" }, { "directivity": [1, 1, 1, 1, 1, 1], "aim": [0, 0, 1] } ]'
if "$GA_SOLVER" "$WORK/ga_omni" > /dev/null 2>&1 && \
   cmp -s "$WORK/ga_omni/rir.wav" "$WORK/ga_two/rir.wav"; then
	say_ok "ga explicit omni" " (rir.wav bit-identical to no directivity)"
else
	say_ng "ga explicit omni" " (rir.wav differs from no directivity)"
fi
dir_refuse "$GA_SOLVER" "ga directivity no aim" ga_dnoaim ga_two.ofd ga_two.ofdx \
	'[ { "directivity": [1, 1, 1, 1, 1, 0] } ]' '"aim"'
dir_refuse "$GA_SOLVER" "ga directivity bad name" ga_dname ga_two.ofd ga_two.ofdx \
	'[ { "directivity": "shotgun", "aim": [1, 0, 0] } ]' 'directivity'
dir_refuse "$GA_SOLVER" "ga directivity range" ga_drange ga_two.ofd ga_two.ofdx \
	'[ { "directivity": -0.25, "aim": [1, 0, 0] } ]' 'directivity'
dir_refuse "$GA_SOLVER" "ga directivity aim len" ga_daim ga_two.ofd ga_two.ofdx \
	'[ { "directivity": "cardioid", "aim": [1, 0, 0, 1] } ]' 'aim'

echo "--- (N) exact obstacle shapes (curved / slanted / volume-and-surface)"
# 障害物は全 shape を形状どおりに扱う (ga_shape.c — FDTD の geom_inside と
# 同じ内外規則)。導出と許容の根拠は ga_convex.ofd / ga_planar.ofd /
# ga_mfp.ofd の先頭コメント。
# (N1) 凸面鏡 : 剛体球の反射エネルギー 1/(4 pi (s + r + 2 s r/a))^2、±5%
ga_run ga_convex ga_convex.ofd ga_convex.ofdx && {
	d="$WORK/ga_convex"
	dump "$d/rir.wav" > "$d/axis.txt"
	chk "ga convex mirror energy" \
		"$(awk -v tc="$(awk 'BEGIN{printf "%.10f", 9.0/343.0}')" '
			{ t = (NR - 1) / 48000; if (t > tc - 0.008 && t < tc + 0.008) e += $1 * $1 }
			END { printf "%.10e", e }' "$d/axis.txt")" \
		"$(awk -v pi="$PI" 'BEGIN{ L = 6 + 3 + 2*6*3/10.0; printf "%.10e", (1/(4*pi*L))^2 }')" 0.05
	grep -q "exact curved solid" "$d/solver.log" \
		&& say_ok "ga curved-solid log" || say_ng "ga curved-solid log"
}
# (N1b) 円錐台の側面 = 非点収差の凸面鏡 (主曲率半径 inf と rho = r/cos beta)
rm -rf "$WORK/ga_cone_mirror"; mkdir -p "$WORK/ga_cone_mirror"
sed -e 's/^geometry = .*/geometry = 2 53 0.0 20.0 30.0 30.0 20.0 20.0 4.0 4.0/' \
    -e "s/^feed = .*/feed = z $(awk 'BEGIN{b=atan2(0.4,1); printf "%.6f 30.0 %.6f", 36+8*cos(b), 10+8*sin(b)}') 1.0 0.0 50.0/" \
    -e "s/^point = z 43.0 30.0 30.0 # axis/point = z $(awk 'BEGIN{b=atan2(0.4,1); printf "%.6f 30.0 %.6f", 36+4*cos(b), 10+4*sin(b)}') # axis/" \
    -e '/# corner$/d' -e '/# behind$/d' \
	"$SRC/ga_convex.ofd" > "$WORK/ga_cone_mirror/ga_convex.ofd"
cp "$SRC/ga_convex.ofdx" "$WORK/ga_cone_mirror/"
if "$GA_SOLVER" "$WORK/ga_cone_mirror" > /dev/null 2>&1; then
	d="$WORK/ga_cone_mirror"
	dump "$d/rir.wav" > "$d/axis.txt"
	chk "ga cone mirror energy" \
		"$(awk -v tc="$(awk 'BEGIN{printf "%.10f", 12.0/343.0}')" '
			{ t = (NR - 1) / 48000; if (t > tc - 0.008 && t < tc + 0.008) e += $1 * $1 }
			END { printf "%.10e", e }' "$d/axis.txt")" \
		"$(awk -v pi="$PI" 'BEGIN{ b = atan2(0.4, 1); rho = 6/cos(b); s = 8; r = 4;
			printf "%.10e", (1/(4*pi))^2 / ((s + r)*(s + r + 2*s*r/rho)) }')" 0.05
else
	say_ng "ga cone mirror energy" " (solver failed)"
fi
# (N2) 遮蔽 : 球を alpha = 1 にした変種 (反射を消して直接音だけを見る)
rm -rf "$WORK/ga_convex_occ"; mkdir -p "$WORK/ga_convex_occ"
cp "$SRC/ga_convex.ofd" "$WORK/ga_convex_occ/"
sed 's/"geometry": 1, "alpha": \[0, 0, 0, 0, 0, 0\]/"geometry": 1, "alpha": [1, 1, 1, 1, 1, 1]/' \
	"$SRC/ga_convex.ofdx" > "$WORK/ga_convex_occ/ga_convex.ofdx"
if "$GA_SOLVER" "$WORK/ga_convex_occ" > /dev/null 2>&1; then
	d="$WORK/ga_convex_occ"
	dump "$d/rir_corner.wav" > "$d/corner.txt"
	dump "$d/rir_behind.wav" > "$d/behind.txt"
	rc=$(awk 'BEGIN{printf "%.10f", sqrt(16*16*2)}')
	chk "ga exact occlusion (miss)" \
		"$(ga_sum "$d/corner.txt" "$(awk -v r="$rc" 'BEGIN{printf "%.10f", r/343.0}')" 0.001)" \
		"$(awk -v r="$rc" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
	awk -v a="$(ga_sum "$d/behind.txt" "$(awk 'BEGIN{printf "%.10f", 32.0/343.0}')" 0.001)" \
	    -v pi="$PI" 'BEGIN { ref = 1/(4*pi*32.0); r = (a < 0 ? -a : a) / ref;
		printf "%-26s |sum|/free-field=%.4f -> %s (< 0.05)\n", "ga exact occlusion (hit)", r, (r < 0.05) ? "OK" : "NG";
		exit (r < 0.05) ? 0 : 1 }' || status=1
else
	say_ng "ga exact occlusion (miss)" " (solver failed)"
fi
# (N3) 斜めの平面 : 三角柱の斜辺の面での鏡面反射 = 平面への鏡像の閉形式
# ga_mirror <sx sy sz> <rx ry rz> <nx ny nz> <d> : |R - S'| (S' = S - 2 ((S.n) - d) n、n は正規化)
ga_mirror() {
	awk -v s="$1" -v r="$2" -v n="$3" -v dd="$4" 'BEGIN {
		split(s, S, " "); split(r, R, " "); split(n, N, " ");
		l = sqrt(N[1]^2 + N[2]^2 + N[3]^2); h = (S[1]*N[1] + S[2]*N[2] + S[3]*N[3] - dd) / l;
		for (i = 1; i <= 3; i++) { Sp = S[i] - 2 * h * N[i] / l; q += (R[i] - Sp)^2 }
		printf "%.10f", sqrt(q) }'
}
ga_run ga_planar ga_planar.ofd ga_planar.ofdx && {
	d="$WORK/ga_planar"
	dump "$d/rir.wav" > "$d/front.txt"
	dump "$d/rir_beyond.wav" > "$d/beyond.txt"
	r1=$(ga_mirror "20 20 15" "25 15 15" "1 1 0" 30)
	t1=$(awk -v r="$r1" 'BEGIN{printf "%.10f", r/343.0}')
	chk "ga prism face reflection" "$(ga_sum "$d/front.txt" "$t1" 0.001)" \
		"$(awk -v r="$r1" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
	chk "ga prism face arrival [s]" "$(ga_peak "$d/front.txt" "$t1" 0.001)" "$t1" 0.01
	r2=$(ga_mirror "20 20 15" "35 5 15" "1 1 0" 30)
	awk -v a="$(ga_sum "$d/beyond.txt" "$(awk -v r="$r2" 'BEGIN{printf "%.10f", r/343.0}')" 0.001)" \
	    -v r="$r2" -v pi="$PI" 'BEGIN { ref = 1/(4*pi*r); q = (a < 0 ? -a : a) / ref;
		printf "%-26s |sum|/would-be=%.4f -> %s (< 0.05, 反射点が面の外)\n", "ga prism off-face rejected", q, (q < 0.05) ? "OK" : "NG";
		exit (q < 0.05) ? 0 : 1 }' || status=1
}
# 斜めの面の入射角 : 同じ三角柱を alpha = 0.5 + 角度依存吸音にすると、
# 反射は R(theta) = (zeta cos - 1)/(zeta cos + 1) 倍 (zeta は Paris の逆解)。
# cos = |(R - S').n| / r1 = 20/(sqrt(2) sqrt(250)) = 0.8944 — 一般の平面では
# 鏡映で方向が回るので、入射角を実経路から求めていることの番人
# (垂直入射 cos = 1 として扱う誤実装は -5% ずれる)。
rm -rf "$WORK/ga_planar_ad"; mkdir -p "$WORK/ga_planar_ad"
cp "$SRC/ga_planar.ofd" "$WORK/ga_planar_ad/"
sed -e 's/"obstacles": \[ { "geometry": 1, "alpha": \[0, 0, 0, 0, 0, 0\]/"angle_dependent_absorption": true, "obstacles": [ { "geometry": 1, "alpha": [0.5, 0.5, 0.5, 0.5, 0.5, 0.5]/' \
	"$SRC/ga_planar.ofdx" > "$WORK/ga_planar_ad/ga_planar.ofdx"
if "$GA_SOLVER" "$WORK/ga_planar_ad" > /dev/null 2>&1; then
	d="$WORK/ga_planar_ad"
	dump "$d/rir.wav" > "$d/front.txt"
	r1=$(ga_mirror "20 20 15" "25 15 15" "1 1 0" 30)
	zt=$(paris_zeta 0.5)
	chk "ga slanted face R(theta)" \
		"$(ga_sum "$d/front.txt" "$(awk -v r="$r1" 'BEGIN{printf "%.10f", r/343.0}')" 0.001)" \
		"$(awk -v r="$r1" -v z="$zt" -v pi="$PI" 'BEGIN{
			c = 20/(sqrt(2)*r); R = (z*c - 1)/(z*c + 1); printf "%.10e", R/(4*pi*r) }')" 0.01
else
	say_ng "ga slanted face R(theta)" " (solver failed)"
fi
rm -rf "$WORK/ga_frustum"; mkdir -p "$WORK/ga_frustum"
sed -e 's/^geometry = .*/geometry = 2 43 0.0 10.0 20.0 20.0 20.0 20.0 4.0 20.0/' \
    -e 's/^feed = .*/feed = z 32.0 20.0 8.0 1.0 0.0 50.0/' \
    -e '/^point = z 35.0/d' \
    -e 's/^point = z 25.0 15.0 15.0 # front/point = z 36.0 20.0 4.0 # front/' \
	"$SRC/ga_planar.ofd" > "$WORK/ga_frustum/ga_planar.ofd"
cp "$SRC/ga_planar.ofdx" "$WORK/ga_frustum/"
if "$GA_SOLVER" "$WORK/ga_frustum" > /dev/null 2>&1; then
	d="$WORK/ga_frustum"
	dump "$d/rir.wav" > "$d/front.txt"
	r1=$(ga_mirror "32 20 8" "36 20 4" "1 0 0.8" 30)
	chk "ga frustum face reflection" \
		"$(ga_sum "$d/front.txt" "$(awk -v r="$r1" 'BEGIN{printf "%.10f", r/343.0}')" 0.001)" \
		"$(awk -v r="$r1" -v pi="$PI" 'BEGIN{printf "%.10e", 1/(4*pi*r)}')" 0.01
else
	say_ng "ga frustum face reflection" " (solver failed)"
fi
# (N4) 平均自由行程 4V/S (Kosten) : 障害物の体積と表面積が形状どおり、±2%
# ga_vs <名前> : "V S" (解析的。楕円の円錐台の側面積だけ数値積分)
ga_vs() {
	awk -v k="$1" -v pi="$PI" 'BEGIN {
		V = 0; S = 0;
		if (k == "sphere")   { V = 4/3*pi*27; S = 4*pi*9 }
		if (k == "cylinder") { V = pi*9*6; S = 2*pi*3*6 + 2*pi*9 }
		if (k == "cone")     { h = 6; r0 = 3; r1 = 1;
		                       V = pi*h/3*(r0^2 + r0*r1 + r1^2);
		                       S = pi*(r0 + r1)*sqrt(h^2 + (r0 - r1)^2) + pi*(r0^2 + r1^2) }
		if (k == "ellcone")  { L = 6; A0 = 3; a = -2.5; B0 = 1; b = 1.5;
		                       V = pi*L*(A0*B0 + (A0*b + B0*a)/2 + a*b/3);
		                       nt = 360; ns = 120; lat = 0;
		                       for (i = 0; i < nt; i++) { th = (i + 0.5)*2*pi/nt; c = cos(th); s = sin(th);
		                         for (j = 0; j < ns; j++) { u = (j + 0.5)/ns; A = A0 + a*u; B = B0 + b*u;
		                           # X(th,u) = (u L, A cos th, B sin th) : |X_th x X_u|
		                           x1 = 0; y1 = -A*s; z1 = B*c; x2 = L; y2 = a*c; z2 = b*s;
		                           cx = y1*z2 - z1*y2; cy = z1*x2 - x1*z2; cz = x1*y2 - y1*x2;
		                           lat += sqrt(cx*cx + cy*cy + cz*cz) } }
		                       S = lat*(2*pi/nt)*(1.0/ns) + pi*A0*B0 + pi*(A0 + a)*(B0 + b) }
		if (k == "pyramid")  { h = 6; a0 = 6; a1 = 2; b0 = 4; b1 = 6;
		                       V = h*(a0*b0 + (a0*(b1 - b0) + b0*(a1 - a0))/2 + (a1 - a0)*(b1 - b0)/3);
		                       # (awk は改行で文が切れるので 1 項ずつ足す)
		                       S = 2*(b0 + b1)/2*sqrt(h^2 + ((a0 - a1)/2)^2);
		                       S += 2*(a0 + a1)/2*sqrt(h^2 + ((b0 - b1)/2)^2);
		                       S += a0*b0 + a1*b1 }
		if (k == "prism")    { V = 18*6; S = 2*18 + (6 + 6 + sqrt(72))*6 }
		if (k == "box")      { V = 6*6*3; S = 2*(36 + 18 + 18) }
		printf "%.10f %.10f", V, S }'
}
for v in "sphere:geometry = 2 2 2.0 8.0 2.0 8.0 2.0 8.0" \
         "cylinder:geometry = 2 12 2.0 8.0 2.0 8.0 2.0 8.0" \
         "cone:geometry = 2 53 2.0 8.0 5.0 5.0 6.0 6.0 2.0 2.0" \
         "ellcone:geometry = 2 51 2.0 8.0 5.0 5.0 6.0 2.0 1.0 5.0" \
         "pyramid:geometry = 2 42 2.0 8.0 5.0 5.0 6.0 4.0 2.0 6.0" \
         "prism:geometry = 2 33 2.0 8.0 2.0 8.0 2.0 2.0 2.0 8.0" \
         "box:geometry = 2 1 2.0 8.0 2.0 8.0 3.5 6.5" \
         "empty:"; do
	nm=${v%%:*}; gl=${v#*:}
	dd="$WORK/ga_mfp_$nm"; rm -rf "$dd"; mkdir -p "$dd"
	if [ -n "$gl" ]; then
		sed "s/^geometry = .*/$gl/" "$SRC/ga_mfp.ofd" > "$dd/ga_mfp.ofd"
	else
		grep -v "^geometry" "$SRC/ga_mfp.ofd" > "$dd/ga_mfp.ofd"
	fi
	cp "$SRC/ga_mfp.ofdx" "$dd/"
	if "$GA_SOLVER" "$dd" > /dev/null 2>&1; then
		vs=$(ga_vs "$nm")
		chk "ga mfp 4V/S $nm" \
			"$(sed -n 's/.*ray tracing: \([0-9]*\) rays, \([0-9]*\) reflections.*/\1 \2/p' "$dd/solver.log" |
			   awk '{ printf "%.10f", $1 * 343.0 * 1.0 / ($2 - $1) }')" \
			"$(echo "$vs" | awk '{ printf "%.10f", 4 * (1000 - $1) / (600 + $2) }')" 0.02
	else
		say_ng "ga mfp 4V/S $nm" " (solver failed)"
	fi
done
# (N5) 全 shape の受理と拒否 : FDTD の (v) と同じ voxel_shapes。外接箱の隅
# (形状の外) の受音点 4 点を受理し、形状の中の受音点は形状を名指しして
# 非零終了する (内外は FDTD と同じ規則)。metadata の形状モデル (楕円体・
# 楕円柱・円錐台 7 個が curved、三角柱・角錐台 6 個が polyhedron)。
rm -rf "$WORK/ga_voxel"; mkdir -p "$WORK/ga_voxel"
cp "$SRC/voxel_shapes.ofd" "$SRC/voxel_shapes.ofdx" "$WORK/ga_voxel/"
if "$GA_SOLVER" "$WORK/ga_voxel" > /dev/null 2> "$WORK/ga_voxel/stderr.log"; then
	say_ok "ga AABB-only points" " (外接箱の隅の受音点 4 点を受理)"
	if [ "$(grep -c '"model": "curved"' "$WORK/ga_voxel/metadata.json")" = 7 ] &&
	   [ "$(grep -c '"model": "polyhedron"' "$WORK/ga_voxel/metadata.json")" = 6 ]; then
		say_ok "ga geometry_models"
	else
		say_ng "ga geometry_models" " (expected 7 curved + 6 polyhedron)"
	fi
else
	say_ng "ga AABB-only points" " ($(head -1 "$WORK/ga_voxel/stderr.log"))"
fi
rm -rf "$WORK/ga_voxel_in"; mkdir -p "$WORK/ga_voxel_in"
sed 's/^point = z 0.125 0.175 0.125$/point = z 0.425 0.425 0.375/' \
	"$SRC/voxel_shapes.ofd" > "$WORK/ga_voxel_in/voxel_shapes.ofd"
cp "$SRC/voxel_shapes.ofdx" "$WORK/ga_voxel_in/"
if "$GA_SOLVER" "$WORK/ga_voxel_in" > /dev/null 2> "$WORK/ga_voxel_in/stderr.log"; then
	say_ng "ga inside-point exit" " (accepted a point inside the ellipsoid)"
elif grep -q "inside rigid geometry #1 (shape 2)" "$WORK/ga_voxel_in/stderr.log"; then
	say_ok "ga inside-point exit" " (refused, names geometry #1)"
else
	say_ng "ga inside-point exit" " (no reason on stderr)"
fi

echo "--- (O) first-order edge diffraction (acoustic.ga.diffraction, BTM vs GTD / continuity)"
# 剛な楔の 1 次エッジ回折 (Biot–Tolstoy–Medwin の時間領域の厳密解)。期待値は
# Keller の GTD の閉形式 (影の奥・高域) と、影の境界をまたぐ全音場の連続性
# (楔の厳密解の性質) — 導出と許容は ga_diffr.ofd / ga_diffr_prism.ofd。
gtd_mag() {   # gtd_mag <rS> <thS度> <rR> <thR度> <thw度> <f> : |p_d| (振幅規約 1/(4 pi r))
	awk -v rS="$1" -v tS="$2" -v rR="$3" -v tR="$4" -v tw="$5" -v f="$6" -v pi="$PI" 'BEGIN {
		d = pi / 180; n = tw / 180; k = 2 * pi * f / 343;
		D = sin(pi / n) / (n * sqrt(2 * pi * k)) * (1 / (cos(pi / n) - cos((tR - tS) * d / n)) \
		    + 1 / (cos(pi / n) - cos((tR + tS) * d / n)));
		if (D < 0) D = -D;
		printf "%.10e", D / (4 * pi * rS) * sqrt(rS / (rR * (rS + rR))) }'
}
ga_run ga_diffr ga_diffr.ofd ga_diffr.ofdx && {
	d="$WORK/ga_diffr"
	dump "$d/rir.wav" > "$d/deep.txt"
	for f in 1000 2000 4000; do
		chk "diffr box GTD ${f} Hz" "$(ga_mag "$d/deep.txt" $f)" \
		    "$(gtd_mag 2 30 3 255 270 $f)" 0.02
	done
	dump "$d/rir_lit.wav" > "$d/lit.txt"
	dump "$d/rir_shadow.wav" > "$d/shadow.txt"
	for f in 500 4000; do
		chk "diffr continuity ${f} Hz" "$(ga_mag "$d/shadow.txt" $f)" \
		    "$(ga_mag "$d/lit.txt" $f)" 0.02
	done
	if grep -q '"diffraction": true' "$d/metadata.json" &&
	   grep -q '"diffraction_edges": 12,' "$d/metadata.json" &&
	   grep -q "first-order edge diffraction (Biot-Tolstoy-Medwin" "$d/solver.log"; then
		say_ok "diffr metadata / log" " (12 edges)"
	else
		say_ng "diffr metadata / log"
	fi
}
ga_run ga_diffr_prism ga_diffr_prism.ofd ga_diffr_prism.ofdx && {
	d="$WORK/ga_diffr_prism"
	dump "$d/rir.wav" > "$d/deep.txt"
	for f in 1000 2000 4000; do
		chk "diffr prism GTD ${f} Hz" "$(ga_mag "$d/deep.txt" $f)" \
		    "$(gtd_mag 2 40 3 280 300 $f)" 0.02
	done
}
dif_variant() {   # dif_variant <case> <ofd の sed 式> <ofdx の sed 式>
	rm -rf "$WORK/$1"; mkdir -p "$WORK/$1"
	sed "$2" "$SRC/ga_diffr.ofd" > "$WORK/$1/ga_diffr.ofd"
	sed "$3" "$SRC/ga_diffr.ofdx" > "$WORK/$1/ga_diffr.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2> "$WORK/$1/stderr.log"
}
# opt-in : false 指定はキー省略 (従来 = 回折なし) とバイト一致し、影の受音点は無音
dif_variant ga_dif_absent 's/x/x/' '/"diffraction"/d; s/"duration_s": 0.5,/"duration_s": 0.5/' || :
if dif_variant ga_dif_false 's/x/x/' 's/"diffraction": true/"diffraction": false/' &&
   cmp -s "$WORK/ga_dif_absent/rir_shadow.wav" "$WORK/ga_dif_false/rir_shadow.wav" &&
   grep -q "warning: point #3 received no energy" "$WORK/ga_dif_false/solver.log"; then
	say_ok "diffr opt-in" " (false = 省略 = 回折なし、ビット一致)"
else
	say_ng "diffr opt-in"
fi
# 相反性 : 音源と受音点 (deep) を入れ替えても回折の応答は同じ (BTM の被積分関数は
# S と R について対称)
if dif_variant ga_dif_recip \
       's/^feed = z 21.000000000 18.267949192 20.000000000/feed = z 17.102222521 20.776457135 20.000000000/; s/^point = z 17.102222521 20.776457135 20.000000000 # deep/point = z 21.000000000 18.267949192 20.000000000 # deep/' \
       's/x/x/'; then
	dump "$WORK/ga_dif_recip/rir.wav" > "$WORK/ga_dif_recip/deep.txt"
	awk 'NR == FNR { a[FNR] = $1; next } { d = $1 - a[FNR]; e += d * d; s += a[FNR] * a[FNR] }
	     END { r = sqrt(e / s); printf "%-26s rel L2 = %.3g -> %s (<= 1e-6)\n", "diffr reciprocity", r, (r <= 1e-6) ? "OK" : "NG"; exit (r <= 1e-6) ? 0 : 1 }' \
	    "$WORK/ga_diffr/deep.txt" "$WORK/ga_dif_recip/deep.txt" || status=1
else
	say_ng "diffr reciprocity" " (solver failed)"
fi
# 遮蔽 : 稜線 -> 受音点 (deep) の経路を別の障害物で塞ぐと回折は届かない
# (行の追加は sed の置換の改行に頼らない — BSD sed は \n を解さない)
if dif_variant ga_dif_block 's/^end$/geometry = 1 1 17.5 18.0 20.2 21.5 0.0 40.0\
end/' 's/x/x/' &&
   grep -q "point #1: edge diffraction from 0 (source, edge)" "$WORK/ga_dif_block/solver.log" &&
   grep -q "warning: point #1 received no energy" "$WORK/ga_dif_block/solver.log"; then
	say_ok "diffr occlusion" " (塞いだ経路は回折しない)"
else
	say_ng "diffr occlusion"
fi
# 室の壁 (床) に接した稜線 4 本は除く (流体側の楔が 90 度 — 回折は厳密に 0)
if dif_variant ga_dif_floor 's/^geometry = 1 1 10.0 20.0 10.0 20.0 2.0 38.0$/geometry = 1 1 10.0 20.0 10.0 20.0 0.0 38.0/' 's/x/x/' &&
   grep -q '"diffraction_edges": 8,' "$WORK/ga_dif_floor/metadata.json" &&
   grep -q '"diffraction_edges_on_walls": 4,' "$WORK/ga_dif_floor/metadata.json"; then
	say_ok "diffr wall edges skipped" " (床の上の 4 本)"
else
	say_ng "diffr wall edges skipped"
fi

# 反射を含む回折 : 剛な床の上の直方体 = 床で鏡映した全空間 (直方体 z -8..8 +
# 音源と鏡像の 2 本)。前者は音源・受音点の鏡像の BTM (反射を含む回折)、後者は
# 反射を含まない回折だけなので、一致が数え方・可視性・係数の番人になる
# (導出は ga_diffr_floor.ofd)。
ga_run ga_diffr_floor ga_diffr_floor.ofd ga_diffr_floor.ofdx &&
ga_run ga_diffr_mirror ga_diffr_mirror.ofd ga_diffr_mirror.ofdx && {
	dump "$WORK/ga_diffr_floor/rir.wav" > "$WORK/ga_diffr_floor/r.txt"
	dump "$WORK/ga_diffr_mirror/rir.wav" > "$WORK/ga_diffr_mirror/r.txt"
	for f in 250 1000 4000; do
		chk "diffr via floor ${f} Hz" "$(ga_mag "$WORK/ga_diffr_floor/r.txt" $f)" \
		    "$(ga_mag "$WORK/ga_diffr_mirror/r.txt" $f)" 0.005
	done
	if grep -q "edge diffraction from 4 (source, edge) pair(s) of 8 edge(s) (3 of them via a specular reflection)" \
	        "$WORK/ga_diffr_floor/solver.log"; then
		say_ok "diffr via floor paths" " (直接 1 + 床の反射を含む 3)"
	else
		say_ng "diffr via floor paths"
	fi
}
# 反射係数 : 経路は床での反射 1 回ごとに R = sqrt(1 - alpha) が掛かる (音源側・
# 受音点側・両方 = R, R, R^2) ので、受音波形は R の 2 次式 h0 + R a + R^2 b に
# なる。R = 0 / 1 / 0.5 の 3 本から a, b を解き、R = 0.8 の波形を予測と比べる
# (係数の落とし忘れ・2 乗の取り違えはここで外れる)。
fl_run() {   # fl_run <case> <floor alpha>
	rm -rf "$WORK/$1"; mkdir -p "$WORK/$1"
	cp "$SRC/ga_diffr_floor.ofd" "$WORK/$1/"
	sed "s/\"alpha\": \[0, 0, 0, 0, 0, 0\]/\"alpha\": [$2, $2, $2, $2, $2, $2]/" \
	    "$SRC/ga_diffr_floor.ofdx" > "$WORK/$1/ga_diffr_floor.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2>&1 && dump "$WORK/$1/rir.wav" > "$WORK/$1/r.txt"
}
if fl_run ga_dfl_r0 1 && fl_run ga_dfl_r05 0.75 && fl_run ga_dfl_r08 0.36; then
	paste "$WORK/ga_dfl_r0/r.txt" "$WORK/ga_diffr_floor/r.txt" "$WORK/ga_dfl_r05/r.txt" \
	      "$WORK/ga_dfl_r08/r.txt" | awk '
		{ h0 = $1; d1 = $2 - h0; d5 = $3 - h0;      # a + b = d1, a/2 + b/4 = d5
		  b = 2 * d1 - 4 * d5; a = d1 - b;
		  p = h0 + 0.8 * a + 0.64 * b; e += ($4 - p) ^ 2; s += $4 ^ 2 }
		END { r = sqrt(e / s);
		      printf "%-26s rel L2 = %.3g -> %s (<= 1e-4)\n", "diffr reflection factor", r, (r <= 1e-4) ? "OK" : "NG";
		      exit (r <= 1e-4) ? 0 : 1 }' || status=1
else
	say_ng "diffr reflection factor" " (solver failed)"
fi
# 反射を含む経路の可視性は実の区間で判定する : 音源の真下 (床から 1.0〜1.1 m) に
# 小さな板を浮かせると、音源 -> 床の反射点の区間だけが遮られる (音源 -> 稜線の
# 直接の経路も、反射点 -> 稜線の区間も板の上下を通る。板自身の稜線は受音点から
# 直方体の陰。板の面は吸音にして、板で反射する経路を除く)。したがって床が吸音
# (反射なし) なら板の有無で rir.wav はバイト一致し、床が剛なら音源側で反射する経路が欠けて波形が変わる。展開した直線
# (鏡像 -> 稜線) だけで可視性を判定すると、剛な床でも板の有無で変わらない。
fl_plate() {   # fl_plate <case> <floor alpha> <plate 0/1> <追加の sed 式>
	rm -rf "$WORK/$1"; mkdir -p "$WORK/$1"
	if [ "$3" = 1 ]; then
		sed 's/^end$/geometry = 1 1 20.7 21.3 17.968 18.568 2.0 2.1\
end/' "$SRC/ga_diffr_floor.ofd" > "$WORK/$1/ga_diffr_floor.ofd"
	else
		cp "$SRC/ga_diffr_floor.ofd" "$WORK/$1/"
	fi
	sed "s/\"alpha\": \[0, 0, 0, 0, 0, 0\]/\"alpha\": [$2, $2, $2, $2, $2, $2]/$4" \
	    "$SRC/ga_diffr_floor.ofdx" > "$WORK/$1/ga_diffr_floor.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2>&1
}
pl_abs='; s/"acoustic": {/"acoustic": { "obstacles": [ { "geometry": 2, "alpha": [1, 1, 1, 1, 1, 1] } ],/'
if fl_plate ga_dpl_open 0 1 "$pl_abs" && fl_plate ga_dpl_abs0 1 0 '' && fl_plate ga_dpl_abs1 1 1 "$pl_abs" &&
   cmp -s "$WORK/ga_dpl_abs0/rir.wav" "$WORK/ga_dpl_abs1/rir.wav"; then
	dump "$WORK/ga_dpl_open/rir.wav" > "$WORK/ga_dpl_open/r.txt"
	paste "$WORK/ga_diffr_floor/r.txt" "$WORK/ga_dpl_open/r.txt" | awk '
		{ d = $1 - $2; e += d * d; s += $1 * $1 }
		END { r = sqrt(e / s);
		      printf "%-26s rel L2 = %.3g -> %s (> 1e-2; 吸音床ではバイト一致)\n", "diffr reflected-leg occl.", r, (r > 1e-2) ? "OK" : "NG";
		      exit (r > 1e-2) ? 0 : 1 }' || status=1
else
	say_ng "diffr reflected-leg occl." " (吸音床で板の有無が一致しない / solver failed)"
fi

# 2 次回折 (diffraction_order = 2) : 厚さ 1 m の衝立の真裏には 2 次回折だけが
# 届く。GTD の 2 重回折の閉形式と、1 次回折の波が 2 本目の稜線の影の境界で
# 途切れる跳びを打ち消すこと (連続性) を見る (導出は ga_diffr2.ofd)。
gtd2_mag() {   # gtd2_mag <f> : |D(240,0) D(0,230)| / 2 / (4 pi sqrt(r1 w r3 (r1+w+r3)))
	awk -v f="$1" -v pi="$PI" '
		function D(a, b,   n, q) { n = 1.5; q = pi / 180;
		  return sin(pi / n) / (n * sqrt(4 * pi * pi * f / 343)) * (1 / (cos(pi / n) - cos((b - a) * q / n)) + 1 / (cos(pi / n) - cos((b + a) * q / n))) }
		BEGIN { v = D(240, 0) * D(0, 230) / 2 / (4 * pi * sqrt(2 * 1 * 3 * 6));
		        printf "%.10e", (v < 0) ? -v : v }'
}
d2_run() {   # d2_run <case> <元のケース> <ofd の sed 式> <ofdx の sed 式>
	mkdir -p "$WORK/$1"
	sed "$3" "$SRC/$2.ofd" > "$WORK/$1/$2.ofd"
	sed "$4" "$SRC/$2.ofdx" > "$WORK/$1/$2.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2> "$WORK/$1/stderr.log"
}
ga_run ga_diffr2 ga_diffr2.ofd ga_diffr2.ofdx && {
	d="$WORK/ga_diffr2"
	dump "$d/rir.wav" | awk 'NR <= 1900' > "$d/deep.txt"
	for f in 2000 4000 8000; do
		chk "diffr2 GTD ${f} Hz" "$(ga_mag "$d/deep.txt" $f)" "$(gtd2_mag $f)" 0.04
	done
	dump "$d/rir_upper.wav" > "$d/upper.txt"
	dump "$d/rir_lower.wav" > "$d/lower.txt"
	for f in 500 4000; do
		chk "diffr2 continuity ${f} Hz" "$(ga_mag "$d/lower.txt" $f)" \
		    "$(ga_mag "$d/upper.txt" $f)" 0.03
	done
}
# 薄い衝立 : 稜線の間隔が 2 cm で、積分の山が細い尾根になる (導出は ga_diffr2_thin.ofd)
half_plane() {   # half_plane <f> : 厚さ 0 の剛な半平面の GTD の振幅
	awk -v f="$1" -v pi="$PI" 'BEGIN {
		k = 2 * pi * f / 343; r0 = sqrt(10); r = 5;
		a = atan2(3, 1); b = 2 * pi - atan2(4, 3);
		D = (1 / cos((b - a) / 2) + 1 / cos((b + a) / 2)) / (2 * sqrt(2 * pi * k));
		if (D < 0) D = -D;
		printf "%.10e", D / (4 * pi * sqrt(r0 * r * (r0 + r))) }'
}
ga_run ga_diffr2_thin ga_diffr2_thin.ofd ga_diffr2_thin.ofdx && {
	d="$WORK/ga_diffr2_thin"
	dump "$d/rir.wav" > "$d/r.txt"
	for f in 500 1000; do
		chk "diffr2 thin screen $f Hz" "$(ga_mag "$d/r.txt" $f)" "$(half_plane $f)" 0.08
	done
	for f in 3600 3700 3800 3900 4000 4100 4200 4300 4400; do
		echo "$(ga_mag "$d/r.txt" $f) $(half_plane $f)"
	done | awk '
		{ v = 20 * log($1 / $2) / log(10); if (NR == 1 || v > hi) hi = v; if (NR == 1 || v < lo) lo = v }
		END { r = hi - lo; ok = (NR == 9 && r <= 0.5);
		      printf "%-26s spread = %.3f dB -> %s (<= 0.5)\n", "diffr2 thin screen ripple", r, ok ? "OK" : "NG";
		      exit ok ? 0 : 1 }' || status=1
}
# 相反性 : 音源と lower を入れ替える (5 mm 隣の upper は音源に近すぎるので外す)。すれすれの端が音源側に来るので、影の境界の
# 山を積分の内側で解像する処理がどちらの向きにも効いていないと合わない
if d2_run ga_d2_recip ga_diffr2 \
       's/^feed = .*/feed = z 16.000001142 19.997382006 21.000000000 1.0 0.0 50.0/; /# upper/d; s/^point = .* # lower/point = z 21.000000000 18.267949192 20.000000000 # lower/' \
       's/x/x/'; then
	dump "$WORK/ga_d2_recip/rir_lower.wav" > "$WORK/ga_d2_recip/r.txt"
	chk "diffr2 reciprocity 4000 Hz" "$(ga_mag "$WORK/ga_d2_recip/r.txt" 4000)" \
	    "$(ga_mag "$WORK/ga_diffr2/lower.txt" 4000)" 0.01
else
	say_ng "diffr2 reciprocity" " (solver failed)"
fi
# 音源・受音点とも上面すれすれ (音源 +0.1 度、受音点 +-0.2 度) : 直接音・1 次・2 次が
# 同時に切り替わる。音源側の影の境界の山も解像できていないと連続にならない
if d2_run ga_d2_graze ga_diffr2 \
       's/^feed = .*/feed = z 21.999996954 20.003490657 20.0 1.0 0.0 50.0/; s/^point = .* # upper/point = z 16.000018277 20.010471955 20.0 # upper/; s/^point = .* # lower/point = z 16.000018277 19.989528045 20.0 # lower/' \
       's/x/x/'; then
	d="$WORK/ga_d2_graze"
	dump "$d/rir_upper.wav" > "$d/upper.txt"
	dump "$d/rir_lower.wav" > "$d/lower.txt"
	for f in 500 4000; do
		chk "diffr2 grazing ${f} Hz" "$(ga_mag "$d/lower.txt" $f)" \
		    "$(ga_mag "$d/upper.txt" $f)" 0.05
	done
else
	say_ng "diffr2 grazing" " (solver failed)"
fi
# 音源・受音点が衝立の上面の延長に厳密に載る (衝立の上端と同じ高さ) : 可視性は
# どちらかに決まり回折の項は境界の上で 0 になるので、素朴な実装は約 2 倍になる。
# 全音場は連続なので、両方を 2 mm 上げた / 下げた計算 (0.06 / 0.04 度) の平均と
# 一致する。17 m の受音点は音源と対称 (反射点が稜線の中点に載る) な配置
lvl_run() {   # lvl_run <case> <y>
	d2_run "$1" ga_diffr2 \
	    "s/^feed = .*/feed = z 22.0 $2 20.0 1.0 0.0 50.0/; /# deep/d; s/^point = .* # upper/point = z 16.0 $2 20.0 # upper/; s/^point = .* # lower/point = z 17.0 $2 20.0 # lower/" \
	    's/x/x/' &&
	dump "$WORK/$1/rir_upper.wav" > "$WORK/$1/upper.txt" &&
	dump "$WORK/$1/rir_lower.wav" > "$WORK/$1/lower.txt"
}
if lvl_run ga_d2_level 20.0 && lvl_run ga_d2_levelp 20.002 && lvl_run ga_d2_levelm 19.998; then
	for r in upper lower; do for f in 500 4000; do
		e=$(awk -v a="$(ga_mag "$WORK/ga_d2_levelp/$r.txt" $f)" \
		        -v b="$(ga_mag "$WORK/ga_d2_levelm/$r.txt" $f)" 'BEGIN { printf "%.10e", (a + b) / 2 }')
		chk "diffr2 level $r ${f} Hz" "$(ga_mag "$WORK/ga_d2_level/$r.txt" $f)" "$e" 0.03
	done; done
else
	say_ng "diffr2 level" " (solver failed)"
fi
# 面に沿う区間の遮蔽 : 衝立の面 y = 20 の上に、室の端まで届く壁 (x 19.3..19.7,
# y 20..40, z 0..40) を立てると、deep への経路 (先頭 1900 標本) は残らない
if d2_run ga_d2_onface ga_diffr2 's/^end$/geometry = 1 1 19.3 19.7 20.0 40.0 0.0 40.0\
end/; /# upper/d; /# lower/d' 's/x/x/'; then
	dump "$WORK/ga_d2_onface/rir.wav" | awk 'NR <= 1900' > "$WORK/ga_d2_onface/r.txt"
	awk -v a="$(ga_mag "$WORK/ga_d2_onface/r.txt" 2000)" -v e="$(ga_mag "$WORK/ga_diffr2/deep.txt" 2000)" 'BEGIN {
		printf "%-26s ratio = %.3g -> %s (<= 1e-3)\n", "diffr2 wall on the face", a / e, (a <= 1e-3 * e) ? "OK" : "NG";
		exit (a <= 1e-3 * e) ? 0 : 1 }' || status=1
else
	say_ng "diffr2 wall on the face" " (solver failed)"
fi
# 既定 (キー省略) は 1 次まで : 1 の明示とバイト一致し、真裏は無音。範囲外は非零終了
if d2_run ga_d2_absent ga_diffr2 's/x/x/' '/"diffraction_order"/d; s/"diffraction": true,/"diffraction": true/' &&
   d2_run ga_d2_one ga_diffr2 's/x/x/' 's/"diffraction_order": 2/"diffraction_order": 1/' &&
   cmp -s "$WORK/ga_d2_absent/rir_upper.wav" "$WORK/ga_d2_one/rir_upper.wav" &&
   grep -q "warning: point #1 received no energy" "$WORK/ga_d2_absent/solver.log"; then
	say_ok "diffr2 opt-in" " (省略 = 1、真裏は無音)"
else
	say_ng "diffr2 opt-in"
fi
if d2_run ga_d2_bad ga_diffr2 's/x/x/' 's/"diffraction_order": 2/"diffraction_order": 5/'; then
	say_ng "diffr2 bad order exit" " (should fail)"
elif grep -q "diffraction_order = 5 is out of range" "$WORK/ga_d2_bad/stderr.log"; then
	say_ok "diffr2 bad order exit" " (refused with the reason)"
else
	say_ng "diffr2 bad order exit" " (no reason on stderr)"
fi
# 3 次・4 次の回折 (平行な稜線の鎖)。導出は ga_diffr_high.ofd / ga_diffr_high_floor.ofd
gtd3_mag() {   # gtd3_mag <f> : 高さの違う衝立 2 枚を越える 3 重の GTD
	awk -v f="$1" -v pi="$PI" '
	function D(a, b) { return sin(pi / n) / (n * sqrt(2 * pi * k)) * \
		(1 / (cos(pi / n) - cos((b - a) / n)) + 1 / (cos(pi / n) - cos((b + a) / n))) }
	BEGIN { n = 1.5; k = 2 * pi * f / 343;
		s0 = sqrt(29); s1 = 7 * sqrt(2); s2 = 1; s3 = sqrt(20);
		v = 0.5 * D(atan2(2, 5), 1.25 * pi) * D(0.25 * pi, 1.5 * pi) * D(0, 1.5 * pi - atan2(1, 2)) \
		    / (4 * pi * sqrt(s0 * s1 * s2 * s3 * (s0 + s1 + s2 + s3)));
		printf "%.10e", (v < 0) ? -v : v }'
}
ga_run ga_diffr_high ga_diffr_high.ofd ga_diffr_high.ofdx && {
	d="$WORK/ga_diffr_high"
	dump "$d/rir.wav" > "$d/r.txt"
	for f in 2000 4000; do
		chk "diffr3 GTD $f Hz" "$(ga_mag "$d/r.txt" $f)" "$(gtd3_mag $f)" 0.04
	done
	if d2_run ga_dh_two ga_diffr_high 's/x/x/' 's/"diffraction_order": 3/"diffraction_order": 2/' &&
	   grep -q "warning: point #1 received no energy" "$WORK/ga_dh_two/solver.log" &&
	   ! grep -q -e "paths are not included" -e "not parallel" "$WORK/ga_dh_two/solver.log" &&
	   grep -q '"diffraction_order": 3,' "$d/metadata.json" &&
	   grep -q "0 of 6 edge pairs are not parallel" "$d/solver.log" &&
	   grep -q "order 3 along parallel edges from 1 path" "$d/solver.log"; then
		say_ok "diffr3 opt-in / log" " (2 次までは無音、3 次は 1 経路)"
	else
		say_ng "diffr3 opt-in / log"
	fi
}
# 厚さ 2 mm の衝立 : 上端の 2 本の間を往復する 4 次まで入れると、厚さ 0 の半平面の
# 厳密解に近づく (2 次までは -5 %、4 次まで入れて -1.3 %。残りは 6 次以上)
if d2_run ga_dh_thin ga_diffr2_thin 's/19.99 20.01/19.999 20.001/' \
       's/"diffraction_order": 2/"diffraction_order": 4/'; then
	dump "$WORK/ga_dh_thin/rir.wav" > "$WORK/ga_dh_thin/r.txt"
	for f in 500 1000 2000; do
		chk "diffr4 half plane $f Hz" "$(ga_mag "$WORK/ga_dh_thin/r.txt" $f)" "$(half_plane $f)" 0.025
	done
else
	say_ng "diffr4 half plane" " (solver failed)"
fi
# 床に立てた衝立 2 枚 = 床で鏡映した全空間。side は 2 次でも比べる
dh_pair() {   # dh_pair <名前> <case の接尾辞> <次数> <受音点> <f...>
	n="$1"; t="$2"; o="$3"; q="$4"; shift 4
	for m in floor mirror; do
		[ -f "$WORK/ga_dh_$m$t/rir_side.wav" ] ||
		d2_run "ga_dh_$m$t" "ga_diffr_high_$m" 's/x/x/' \
		       "s/\"diffraction_order\": 4/\"diffraction_order\": $o/" ||
			{ say_ng "$n" " (solver failed)"; return; }
	done
	w=rir_side.wav; [ "$q" = behind ] && w=rir.wav
	for m in floor mirror; do dump "$WORK/ga_dh_$m$t/$w" > "$WORK/ga_dh_$m$t/$q.txt"; done
	for f in "$@"; do
		chk "$n $f Hz" "$(ga_mag "$WORK/ga_dh_floor$t/$q.txt" $f)" \
		    "$(ga_mag "$WORK/ga_dh_mirror$t/$q.txt" $f)" "$DH_TOL"
	done
}
rm -rf "$WORK/ga_dh_floor4" "$WORK/ga_dh_mirror4" "$WORK/ga_dh_floor2" "$WORK/ga_dh_mirror2"
DH_TOL=0.01
dh_pair "diffr4 via floor" 4 4 behind 250 1000 4000
DH_TOL=0.002
# 2 次 : 面を下りて床で反射し同じ稜線へ戻る経路を落とすと 0.7〜0.8 % ずれる
dh_pair "diffr2 same edge" 2 2 side 125 300
# 相反性 (4 次まで) : 音源と behind を入れ替える
if d2_run ga_dh_recip ga_diffr_high_floor \
       's/^feed = .*/feed = z 10.05 11.05 11.4 1.0 0.0 50.0/; s/^point = .* # behind/point = z 3.05 8.05 11.25 # behind/; /# side/d' 's/x/x/'; then
	dump "$WORK/ga_dh_recip/rir.wav" > "$WORK/ga_dh_recip/r.txt"
	for f in 1000 4000; do
		chk "diffr4 reciprocity $f Hz" "$(ga_mag "$WORK/ga_dh_recip/r.txt" $f)" \
		    "$(ga_mag "$WORK/ga_dh_floor4/behind.txt" $f)" 0.01
	done
else
	say_ng "diffr4 reciprocity" " (solver failed)"
fi
# 同じ高さの衝立 : 稜線が互いの影の境界に厳密に載り、かすめる区間を 1/2 (両側なら
# 1/4) と数える。全音場は高さについて連続なので、衝立 2 を 1 mm 上げた / 下げた
# 計算 (かすめる区間が無く、代わりに回折の項が鋭い山になる) の平均と一致する
eq_run() {   # eq_run <case> <衝立 2 の上端>
	d2_run "$1" ga_diffr_high_mirror \
	    "/^feed = .* 8.75 /d; s/^geometry = 1 1 5.0 5.4 .*/geometry = 1 1 5.0 5.4 0.0 20.0 0.0 12.5/; s/^geometry = 1 1 8.0 8.4 .*/geometry = 1 1 8.0 8.4 0.0 20.0 0.0 $2/; /# side/d" 's/x/x/' &&
	dump "$WORK/$1/rir.wav" > "$WORK/$1/r.txt"
}
if eq_run ga_dh_eq 12.5 && eq_run ga_dh_eqp 12.501 && eq_run ga_dh_eqm 12.499; then
	for f in 250 500; do
		e=$(awk -v a="$(ga_mag "$WORK/ga_dh_eqp/r.txt" $f)" -v b="$(ga_mag "$WORK/ga_dh_eqm/r.txt" $f)" \
		        'BEGIN { printf "%.10e", (a + b) / 2 }')
		chk "diffr4 equal heights $f Hz" "$(ga_mag "$WORK/ga_dh_eq/r.txt" $f)" "$e" 0.04
	done
else
	say_ng "diffr4 equal heights" " (solver failed)"
fi
# 反射回数の上限 : 省いた経路の数を log に出し、範囲外の値は非零終了。
# 幅の限られた衝立 2 枚は、床に接する 4 本を除いて 1 枚に 8 本 (上端 4、縦 4)。
# 全 16 本の組は 120、平行な組は x・y 方向が各 C(4,2) = 6、縦が C(8,2) = 28 の計 40
# なので、3 次以上の対象外は 80 組。経路の数は上限を超えるので非零終了
if d2_run ga_dh_refl0 ga_diffr_high_floor '/# side/d' 's/"diffraction_reflections": 5/"diffraction_reflections": 0/' &&
   grep -q ": 2 edge paths to integrate; 22 paths with more than 0 specular" "$WORK/ga_dh_refl0/solver.log" &&
   ! d2_run ga_dh_refl6 ga_diffr_high_floor 's/x/x/' 's/"diffraction_reflections": 5/"diffraction_reflections": 6/' &&
   grep -q "diffraction_reflections = 6 is out of range" "$WORK/ga_dh_refl6/stderr.log" &&
   ! d2_run ga_dh_many ga_diffr_high_floor 's/ 0\.0 20\.0 10\.0 1/ 4.0 13.0 10.0 1/' 's/1, 1, 1, 1, 1, 1/0, 0, 0, 0, 0, 0/' &&
   grep -q "80 of 120 edge pairs are not parallel" "$WORK/ga_dh_many/solver.log" &&
   grep -q "needs more than 20000 edge paths" "$WORK/ga_dh_many/stderr.log"; then
	say_ok "diffr4 reflection limit" " (省いた数を log に出す、6 と 20000 経路超は拒否)"
else
	say_ng "diffr4 reflection limit"
fi
# 並列にするのは鎖ごとの計算だけなので、スレッド数によらずビット一致
mkdir -p "$WORK/ga_dh_t1"
cp "$SRC/ga_diffr_high_floor.ofd" "$SRC/ga_diffr_high_floor.ofdx" "$WORK/ga_dh_t1/"
if OMP_NUM_THREADS=1 "$GA_SOLVER" "$WORK/ga_dh_t1" > /dev/null 2>&1 &&
   cmp -s "$WORK/ga_dh_t1/rir.wav" "$WORK/ga_dh_floor4/rir.wav" &&
   cmp -s "$WORK/ga_dh_t1/rir_side.wav" "$WORK/ga_dh_floor4/rir_side.wav"; then
	say_ok "diffr4 thread invariance" " (1 スレッドとビット一致)"
else
	say_ng "diffr4 thread invariance"
fi
# 床に立てた衝立 = 床で鏡映した全空間 (稜線の間での反射を含む)
ga_run ga_diffr2_floor ga_diffr2_floor.ofd ga_diffr2_floor.ofdx &&
ga_run ga_diffr2_mirror ga_diffr2_mirror.ofd ga_diffr2_mirror.ofdx && {
	dump "$WORK/ga_diffr2_floor/rir.wav" > "$WORK/ga_diffr2_floor/r.txt"
	dump "$WORK/ga_diffr2_mirror/rir.wav" > "$WORK/ga_diffr2_mirror/r.txt"
	for f in 500 1000 4000; do
		chk "diffr2 via floor ${f} Hz" "$(ga_mag "$WORK/ga_diffr2_floor/r.txt" $f)" \
		    "$(ga_mag "$WORK/ga_diffr2_mirror/r.txt" $f)" 0.01
	done
}
# 床を突き抜けた衝立 (z -2..4、床は z = 1) は、室の中では床に立てた衝立
# (z 1..4) と同じ物体。床の下の稜線や端が音場に入ると合わない
if d2_run ga_d2_deep ga_diffr2_floor \
       's/^geometry = 1 1 19.0 20.0 17.0 20.0 1.0 4.0/geometry = 1 1 19.0 20.0 17.0 20.0 -2.0 4.0/' 's/x/x/'; then
	dump "$WORK/ga_d2_deep/rir.wav" > "$WORK/ga_d2_deep/r.txt"
	paste "$WORK/ga_diffr2_floor/r.txt" "$WORK/ga_d2_deep/r.txt" | awk '
		{ d = $1 - $2; e += d * d; s += $1 * $1 }
		END { r = sqrt(e / s);
		      printf "%-26s rel L2 = %.3g -> %s (<= 1e-6)\n", "diffr2 through the floor", r, (r <= 1e-6) ? "OK" : "NG";
		      exit (r <= 1e-6) ? 0 : 1 }' || status=1
else
	say_ng "diffr2 through the floor" " (solver failed)"
fi
# 回折の積分は OpenMP で並列だが、足し込みは経路の番号順 : スレッド数 1 と 4 で一致
mkdir -p "$WORK/ga_d2_t1" "$WORK/ga_d2_t4"
cp "$SRC/ga_diffr2_floor.ofd" "$SRC/ga_diffr2_floor.ofdx" "$WORK/ga_d2_t1/"
cp "$SRC/ga_diffr2_floor.ofd" "$SRC/ga_diffr2_floor.ofdx" "$WORK/ga_d2_t4/"
if OMP_NUM_THREADS=1 "$GA_SOLVER" "$WORK/ga_d2_t1" > /dev/null 2>&1 &&
   OMP_NUM_THREADS=4 "$GA_SOLVER" "$WORK/ga_d2_t4" > /dev/null 2>&1 &&
   cmp -s "$WORK/ga_d2_t1/rir.wav" "$WORK/ga_d2_t4/rir.wav"; then
	say_ok "diffr2 thread invariance" " (1 と 4 スレッドがビット一致)"
else
	say_ng "diffr2 thread invariance"
fi
# 反射係数 : 1 本の経路の床での反射は稜線の前・間・後の 0〜3 回なので、波形は
# R の 3 次式。R = 0 / 0.4 / 0.7 / 1 の 4 本を通る 3 次式で R = 0.9 を予測する
f2_run() {   # f2_run <case> <floor alpha>
	d2_run "$1" ga_diffr2_floor 's/x/x/' \
	    "s/\"alpha\": \[0, 0, 0, 0, 0, 0\]/\"alpha\": [$2, $2, $2, $2, $2, $2]/" &&
	dump "$WORK/$1/rir.wav" > "$WORK/$1/r.txt"
}
if f2_run ga_d2r0 1 && f2_run ga_d2r4 0.84 && f2_run ga_d2r7 0.51 && f2_run ga_d2r9 0.19; then
	paste "$WORK/ga_d2r0/r.txt" "$WORK/ga_d2r4/r.txt" "$WORK/ga_d2r7/r.txt" \
	      "$WORK/ga_diffr2_floor/r.txt" "$WORK/ga_d2r9/r.txt" | awk '
		function L(i,   j, v) { v = 1; for (j = 1; j <= 4; j++) if (j != i) v *= (0.9 - x[j]) / (x[i] - x[j]); return v }
		BEGIN { x[1] = 0; x[2] = 0.4; x[3] = 0.7; x[4] = 1; for (i = 1; i <= 4; i++) w[i] = L(i) }
		{ p = w[1] * $1 + w[2] * $2 + w[3] * $3 + w[4] * $4; e += ($5 - p) ^ 2; s += $5 ^ 2 }
		END { r = sqrt(e / s);
		      printf "%-26s rel L2 = %.3g -> %s (<= 1e-4)\n", "diffr2 reflection factor", r, (r <= 1e-4) ? "OK" : "NG";
		      exit (r <= 1e-4) ? 0 : 1 }' || status=1
else
	say_ng "diffr2 reflection factor" " (solver failed)"
fi

# 障害物の面での反射を含む回折 : 室の床を 1 m 下げ、厚さ 1 m の板 (geometry #2、
# 室いっぱい) を敷いて上面を元の床の高さに合わせると、板の上は元の床と同じ境界
# なので、床の計算 (壁での反射) と同じ波形になる。1 次は床の alpha = 0.36、2 次
# (稜線の間での反射を含む) は 0.19 の計算と比べる
slab_vs() {   # slab_vs <label> <case> <元のケース> <次数の反射係数の alpha> <床の計算の波形>
	mkdir -p "$WORK/$2"
	sed 's/^zmesh = 1.0 20 21.0/zmesh = 0.0 21 21.0/; s/^end$/geometry = 1 1 0.0 40.0 0.0 40.0 0.0 1.0\
end/' "$SRC/$3.ofd" > "$WORK/$2/$3.ofd"
	sed "s/\"alpha\": \[0, 0, 0, 0, 0, 0\]/\"alpha\": [1, 1, 1, 1, 1, 1]/; s/\"acoustic\": {/\"acoustic\": { \"obstacles\": [ { \"geometry\": 2, \"alpha\": [$4, $4, $4, $4, $4, $4] } ],/" \
	    "$SRC/$3.ofdx" > "$WORK/$2/$3.ofdx"
	if "$GA_SOLVER" "$WORK/$2" > /dev/null 2>&1; then
		dump "$WORK/$2/rir.wav" > "$WORK/$2/r.txt"
		rel_l2 "$1" "$5" "$WORK/$2/r.txt" 1e-6
	else
		say_ng "$1" " (solver failed)"
	fi
}
rel_l2() {   # rel_l2 <label> <基準の波形> <比べる波形> <許容>
	paste "$2" "$3" | awk -v lb="$1" -v tol="$4" '
		{ d = $1 - $2; e += d * d; s += $1 * $1 }
		END { r = (s > 0) ? sqrt(e / s) : 1; ok = (s > 0 && r <= tol);
		      printf "%-26s rel L2 = %.3g -> %s (<= %g)\n", lb, r, ok ? "OK" : "NG", tol;
		      exit ok ? 0 : 1 }' || status=1
}
slab_vs "diffr via a slab" ga_dsl_1 ga_diffr_floor 0.36 "$WORK/ga_dfl_r08/r.txt"
slab_vs "diffr2 via a slab" ga_dsl_2 ga_diffr2_floor 0.19 "$WORK/ga_d2r9/r.txt"
# 有限の斜めの面 : 反射板の alpha = 0 と 1 の差 = 鏡像音源が稜線の見える区間だけを
# 照らす計算 (指向性つき — 導出は ga_diffr_face.ofd)
face_run() {   # face_run <case> <ofd の sed 式> <ofdx の sed 式>
	mkdir -p "$WORK/$1"
	sed "$2" "$SRC/ga_diffr_face.ofd" > "$WORK/$1/ga_diffr_face.ofd"
	sed "$3" "$SRC/ga_diffr_face.ofdx" > "$WORK/$1/ga_diffr_face.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2>&1 && dump "$WORK/$1/rir.wav" > "$WORK/$1/r.txt"
}
face_abs='s/"geometry": 2, "alpha": \[0, 0, 0, 0, 0, 0\]/"geometry": 2, "alpha": [1, 1, 1, 1, 1, 1]/'
if ga_run ga_diffr_face_img ga_diffr_face_img.ofd ga_diffr_face_img.ofdx &&
   face_run ga_dface 's/x/x/' 's/x/x/' && face_run ga_dface_abs 's/x/x/' "$face_abs"; then
	dump "$WORK/ga_diffr_face_img/rir.wav" > "$WORK/ga_diffr_face_img/r.txt"
	paste "$WORK/ga_dface/r.txt" "$WORK/ga_dface_abs/r.txt" | awk '{ printf "%.10e\n", $1 - $2 }' \
	    > "$WORK/ga_dface/d.txt"
	rel_l2 "diffr via oblique face" "$WORK/ga_diffr_face_img/r.txt" "$WORK/ga_dface/d.txt" 0.01
else
	say_ng "diffr via oblique face" " (solver failed)"
fi
# 相反性 : 音源と受音点を入れ替えると、反射は稜線の後 (受音点側) に移る
if face_run ga_dface_o 's/x/x/' '/"directivity"/d' &&
   face_run ga_dface_r 's/^feed = .*/feed = z 17.1 20.78 20.3 1.0 0.0 50.0/; s/^point = .*/point = z 21.0 17.5 20.0 # deep/' \
            '/"directivity"/d'; then
	rel_l2 "diffr face reciprocity" "$WORK/ga_dface_o/r.txt" "$WORK/ga_dface_r/r.txt" 1e-6
else
	say_ng "diffr face reciprocity" " (solver failed)"
fi

# 別々の障害物の間の 2 次回折 (diffraction_between_obstacles、既定 false) : 導出は
# ga_diffr_gap*.ofd
gtdg() {   # gtdg <skew 0/1> <r1> <w> <r3> <thS> <th12> <th21> <thR> <f>
	awk -v sk="$1" -v r1="$2" -v w="$3" -v r3="$4" -v a="$5" -v b="$6" -v c="$7" -v e="$8" -v f="$9" -v pi="$PI" '
		function D(x, y,   n, q) { n = 1.5; q = pi / 180;
		  return sin(pi / n) / (n * sqrt(4 * pi * pi * f / 343)) * (1 / (cos(pi / n) - cos((x - y) * q / n)) + 1 / (cos(pi / n) - cos((x + y) * q / n))) }
		BEGIN { v = D(b, a) * D(e, c) / (4 * pi);
		        # v /= a ? b : c は macOS の awk が (v /= a) ? .. と読むので分ける
		        if (sk + 0) v = v / sqrt(r1 * (r1 + w) * r3 * (w + r3));
		        else v = v / sqrt(r1 * w * r3 * (r1 + w + r3));
		        printf "%.10e", (v < 0) ? -v : v }'
}
gap_run() {   # gap_run <case> <元のケース> <ofd の sed 式> <ofdx の sed 式>
	d2_run "$1" "$2" "$3" "$4" && dump "$WORK/$1/rir.wav" > "$WORK/$1/r.txt"
}
gap_off='s/"diffraction_between_obstacles": true/"diffraction_between_obstacles": false/'
ga_run ga_diffr_gap ga_diffr_gap.ofd ga_diffr_gap.ofdx && {
	d="$WORK/ga_diffr_gap"
	for r in deep upper lower; do dump "$d/rir_$r.wav" | awk 'NR <= 3000' > "$d/$r.txt"; done
	for f in 2000 4000 8000; do
		chk "gap GTD ${f} Hz" "$(ga_mag "$d/deep.txt" $f)" \
		    "$(gtdg 0 3.08058436 7.81024968 2.7513633 13.1340223 230.194429 50.1944289 250.906508 $f)" 0.04
	done
	for f in 500 4000; do
		chk "gap continuity ${f} Hz" "$(ga_mag "$d/lower.txt" $f)" "$(ga_mag "$d/upper.txt" $f)" 0.03
	done
}
# 既定 (キー省略) = false。次数 1 のままの指定は効かないので warning を出す
if gap_run ga_gap_off ga_diffr_gap 's/x/x/' "$gap_off" &&
   gap_run ga_gap_abs ga_diffr_gap 's/x/x/' '/"diffraction_between_obstacles"/d; s/"diffraction_order": 2,/"diffraction_order": 2/' &&
   cmp -s "$WORK/ga_gap_off/rir_upper.wav" "$WORK/ga_gap_abs/rir_upper.wav" &&
   grep -q "warning: point #1 received no energy" "$WORK/ga_gap_abs/solver.log" &&
   gap_run ga_gap_o1 ga_diffr_gap 's/x/x/' 's/"diffraction_order": 2/"diffraction_order": 1/' &&
   grep -q "warning: diffraction_between_obstacles needs" "$WORK/ga_gap_o1/solver.log"; then
	say_ok "gap opt-in" " (false = 省略、次数 1 では warning)"
else
	say_ng "gap opt-in"
fi
# ねじれの 2 稜線 : true と false の差を、最初の到達から 1 m ぶんの窓で比べる
if gap_run ga_gap_sk ga_diffr_gap_skew 's/x/x/' 's/x/x/' &&
   gap_run ga_gap_sk0 ga_diffr_gap_skew 's/x/x/' "$gap_off"; then
	paste "$WORK/ga_gap_sk/r.txt" "$WORK/ga_gap_sk0/r.txt" | awk -v pi="$PI" '
		BEGIN { n0 = int((1.5 * sqrt(2) + 4.2) / 343 * 48000); m = int(48000 / 343) }
		NR <= n0 + m { i = NR - 1 - n0 - m / 2;
		  printf "%.10e\n", ($1 - $2) * ((i < 0) ? 1 : 0.5 + 0.5 * cos(pi * i / (m / 2))) }' > "$WORK/ga_gap_sk/d.txt"
	for f in 2000 4000 8000; do
		chk "gap skew GTD ${f} Hz" "$(ga_mag "$WORK/ga_gap_sk/d.txt" $f)" \
		    "$(gtdg 1 2.121320344 2 2.2 45 180 180 45 $f)" 0.05
	done
else
	say_ng "gap skew GTD" " (solver failed)"
fi
if gap_run ga_gap_skr ga_diffr_gap_skew \
       's/^feed = .*/feed = z 23.555634918610 20.0 21.555634918610 1.0 0.0 50.0/; s/^point = .*/point = z 18.5 21.5 20.0 # above/' \
       's/x/x/'; then
	rel_l2 "gap reciprocity" "$WORK/ga_gap_sk/r.txt" "$WORK/ga_gap_skr/r.txt" 1e-4
else
	say_ng "gap reciprocity" " (solver failed)"
fi
if gap_run ga_gap_fl ga_diffr_gap_floor 's/x/x/' 's/x/x/' && gap_run ga_gap_mi ga_diffr_gap_mirror 's/x/x/' 's/x/x/'; then
	rel_l2 "gap via floor" "$WORK/ga_gap_mi/r.txt" "$WORK/ga_gap_fl/r.txt" 0.01
else
	say_ng "gap via floor" " (solver failed)"
fi
# 反射板の端 : 反射点が板の縁を横切ると「板で反射 -> 稜線」が途切れるが、「板の縁 ->
# 稜線」の回折が補う (板の縁を反射点の両側 4 mm に置いた 2 本。片方だけなら 1.8 倍違う)
plate_run() {   # plate_run <case> <板の縁の y> <板の反対の縁の y>
	gap_run "$1" ga_diffr_gap_skew "s/^geometry = 1 1 22.*/geometry = 1 1 24.0 24.4 $2 $3 2.0 38.0/; s/^feed = .*/feed = z 21.0 17.5 20.0 1.0 0.0 50.0/; s/^point = .*/point = z 17.1 20.78 20.3 # deep/" 's/x/x/'
}
if plate_run ga_gap_pa 18.567428571 19.267428571 && plate_run ga_gap_pb 18.575428571 19.275428571; then
	for r in pa pb; do awk 'NR <= 2600' "$WORK/ga_gap_$r/r.txt" > "$WORK/ga_gap_$r/c.txt"; done
	chk "gap reflector end 500 Hz" "$(ga_mag "$WORK/ga_gap_pb/c.txt" 500)" "$(ga_mag "$WORK/ga_gap_pa/c.txt" 500)" 0.03
else
	say_ng "gap reflector end" " (solver failed)"
fi

# 面の吸音を入れた回折 (acoustic.ga.diffraction_absorption)。期待値はインピーダンス楔の
# 厳密解と 2 次元の波動計算 — 導出は ga_diffr_abs.ofd / ga_diffr_abs_screen.ofd
abs_run() {   # abs_run <case> <元のケース> <ofd の sed 式> <ofdx の sed 式>
	d2_run "$1" "$2" "$3" "$4" && dump "$WORK/$1/rir.wav" > "$WORK/$1/r.txt"
}
abs_db() {   # abs_db <label> <吸音ありの波形> <剛の波形> <f> <期待値 dB> <許容 dB>
	chkabs "$1" "$(awk -v a="$(ga_mag "$2" "$4")" -v b="$(ga_mag "$3" "$4")" \
		'BEGIN { print (a > 0 && b > 0) ? 20 * log(a / b) / log(10) : 99 }')" "$5" "$6" dB
}
az='s/"alpha": \[0\.[^]]*\]/"alpha": [0, 0, 0, 0, 0, 0]/'      # 障害物を剛にする
if abs_run ga_da ga_diffr_abs 's/x/x/' 's/x/x/' && abs_run ga_da0 ga_diffr_abs 's/x/x/' "$az"; then
	d="$WORK/ga_da"
	for _e in "1000 0.8683" "2000 0.7117" "4000 0.5015"; do
		set -- $_e
		chk "diffr absorb exact $1 Hz" "$(ga_mag "$d/r.txt" "$1")" \
		    "$(awk -v a="$(ga_mag "$WORK/ga_da0/r.txt" "$1")" -v r="$2" 'BEGIN { print a * r }')" 0.03
	done
	for _r in refa refb lit shadow; do dump "$d/rir_$_r.wav" > "$d/$_r.txt"; done
	for f in 500 4000; do
		chk "diffr absorb refl. $f Hz" "$(ga_mag "$d/refb.txt" $f)" "$(ga_mag "$d/refa.txt" $f)" 0.03
		chk "diffr absorb shadow $f Hz" "$(ga_mag "$d/shadow.txt" $f)" "$(ga_mag "$d/lit.txt" $f)" 0.03
	done
else
	say_ng "diffr absorb exact" " (solver failed)"
fi
an='s/^feed = .*/feed = z 51.0 48.267949192 50.0 1.0 0.0 50.0/; s/^point = .* # far/point = z 48.007610604 50.174311485 50.0 # far/'
if abs_run ga_dan ga_diffr_abs "$an" 's/x/x/' && abs_run ga_dan0 ga_diffr_abs "$an" "$az"; then
	abs_db "diffr absorb near 250 Hz" "$WORK/ga_dan/r.txt" "$WORK/ga_dan0/r.txt" 250 -3.4 1
	abs_db "diffr absorb near 500 Hz" "$WORK/ga_dan/r.txt" "$WORK/ga_dan0/r.txt" 500 -4.5 1
else
	say_ng "diffr absorb near" " (solver failed)"
fi
abs_scr() {   # abs_scr <名前> <ofd の sed 式> <ofdx の sed 式> <500 Hz dB> <1 kHz dB> <許容>
	if abs_run "ga_das_$1" ga_diffr_abs_screen "$2" "$3" && abs_run "ga_das0_$1" ga_diffr_abs_screen "$2" "$az; $3"; then
		abs_db "diffr absorb $1 500 Hz" "$WORK/ga_das_$1/r.txt" "$WORK/ga_das0_$1/r.txt" 500 "$4" "$6"
		abs_db "diffr absorb $1 1 kHz" "$WORK/ga_das_$1/r.txt" "$WORK/ga_das0_$1/r.txt" 1000 "$5" "$6"
	else
		say_ng "diffr absorb $1" " (solver failed)"
	fi
}
one='s/^geometry = 1 1 50.0 50.3/geometry = 1 1 50.0 50.6/; /^geometry = 1 1 52.1/d; s/^point = .*/point = z 52.6 50.0 49.0/'
j1='/"geometry": 2,/d; s/"diffraction_order": 3/"diffraction_order": 2/'
abs_scr two "$one; s/^feed = .*/feed = z 48.0 50.0 49.0 1.0 0.0 50.0/" "$j1" -1.42 -1.92 0.8
abs_scr over "$one; s/^feed = .*/feed = z 48.0 50.0 50.1 1.0 0.0 50.0/" "$j1" -1.05 -1.40 1.0
abs_scr three 's/x/x/' 's/x/x/' -2.19 -2.92 1.0
abs_scr four 's/0.0 51.2$/0.0 50.0/; s/^point = .*/point = z 53.9 50.0 48.5/' 's/"diffraction_order": 3/"diffraction_order": 4/' -2.29 -2.34 2
# 相反性 (3 次、音源と受音点を入れ替える)
if abs_run ga_das_sw ga_diffr_abs_screen "s/^feed = .*/feed = z 53.9 50.0 49.7 1.0 0.0 50.0/; s/^point = .*/point = z 48.5 50.0 48.5/" 's/x/x/'; then
	rel_l2 "diffr absorb reciprocity" "$WORK/ga_das_three/r.txt" "$WORK/ga_das_sw/r.txt" 0.01
else
	say_ng "diffr absorb reciprocity" " (solver failed)"
fi
# 吸音 0 の面は、キーを省いた (= false の) 剛な回折とビット一致。吸音のある面でも、
# 省略・false は同じ剛な回折で、log がそう言う
kf='s/"diffraction_absorption": true/"diffraction_absorption": false/'
kn='/"diffraction_absorption"/d; s/"diffraction_between_obstacles": true,/"diffraction_between_obstacles": true/'
if abs_run ga_das_kf ga_diffr_abs_screen 's/x/x/' "$kf" && abs_run ga_das_kn ga_diffr_abs_screen 's/x/x/' "$kn" &&
   cmp -s "$WORK/ga_das_kf/rir.wav" "$WORK/ga_das_kn/rir.wav" &&
   cmp -s "$WORK/ga_das_kf/rir.wav" "$WORK/ga_das0_three/rir.wav" &&
   ! cmp -s "$WORK/ga_das_kf/rir.wav" "$WORK/ga_das_three/rir.wav" &&
   grep -q "warning.*computed for rigid faces" "$WORK/ga_das_kn/solver.log" &&
   grep -q '"diffraction_absorption": false' "$WORK/ga_das_kn/metadata.json" &&
   grep -q '"diffraction_absorption": true' "$WORK/ga_das_three/metadata.json"; then
	say_ok "diffr absorb opt-in" " (省略 = false = 吸音 0 の面、ビット一致)"
else
	say_ng "diffr absorb opt-in"
fi
if abs_run ga_das_nd ga_diffr_abs_screen 's/x/x/' 's/"diffraction": true/"diffraction": false/' &&
   grep -q "warning: acoustic.ga.diffraction_absorption needs diffraction = true" "$WORK/ga_das_nd/solver.log" &&
   grep -q '"diffraction_absorption": false' "$WORK/ga_das_nd/metadata.json"; then
	say_ok "diffr absorb needs diffr" " (回折なしでは効かないと言う)"
else
	say_ng "diffr absorb needs diffr"
fi
cp "$WORK/ga_das_three/rir.wav" "$WORK/ga_das_three/first.wav"
if OMP_NUM_THREADS=1 "$GA_SOLVER" "$WORK/ga_das_three" > /dev/null 2>&1 &&
   cmp -s "$WORK/ga_das_three/first.wav" "$WORK/ga_das_three/rir.wav" &&
   OMP_NUM_THREADS=4 "$GA_SOLVER" "$WORK/ga_das_three" > /dev/null 2>&1 &&
   cmp -s "$WORK/ga_das_three/first.wav" "$WORK/ga_das_three/rir.wav"; then
	say_ok "diffr absorb determinism" " (1 / 4 スレッドがビット一致)"
else
	say_ng "diffr absorb determinism"
fi

echo "--- (Q) non-rectangular room (acoustic.room.fill, both solvers)"
# 直方体の余りを「室の一部」の障害物で埋めた室。導出は room_rot.ofd
json_num() {   # json_num <metadata.json> <キー> : 最初に現れる "キー": 数値 ("[" は飛ばす)
	awk -v k="\"$2\": " '{ i = index($0, k); if (i) { s = substr($0, i + length(k)); gsub(/^\[/, "", s);
		sub(/[,}\] \r].*/, "", s); print s; exit } }' "$1"
}
ga_run room_rot_g room_rot.ofd room_rot.ofdx && ga_run room_rot_ga room_rot_ga.ofd room_rot_ga.ofdx && {
	d="$WORK/room_rot_g"; e="$WORK/room_rot_ga"
	chk "room rot GA volume" "$(json_num "$d/metadata.json" volume_m3)" 16 1e-6
	chk "room rot GA surface" "$(json_num "$d/metadata.json" surface_m2)" 38.627416998 1e-6
	chk "room rot GA band lo" "$(json_num "$d/metadata.json" valid_band_hz)" \
	    "$(json_num "$e/metadata.json" valid_band_hz)" 1e-5
	dump "$d/rir.wav" | awk 'NR <= 720' > "$d/r.txt"
	dump "$e/rir.wav" | awk 'NR <= 720' > "$e/r.txt"
	rel_l2 "room rot GA early" "$e/r.txt" "$d/r.txt" 1e-5
}
room_energy() {   # room_energy <dir> : 受音点 8 点の 150..420 Hz のエネルギーの和
	_fs=$(json_num "$1/metadata.json" sample_rate)
	for _r in rir.wav rir_r2.wav rir_r3.wav rir_r4.wav rir_r5.wav rir_r6.wav rir_r7.wav rir_r8.wav; do
		dump "$1/$_r" | awk -v fs="$_fs" -v pi="$PI" '
			{ s[NR-1] = $1; n = NR }
			END { for (f = 150; f <= 420; f += 10) { w = 2 * pi * f / fs; c = 2 * cos(w); a = b = 0;
			        for (i = 0; i < n; i++) { t = s[i] + c * a - b; b = a; a = t }
			        e += a * a + b * b - c * a * b }
			      printf "%.10e\n", e }'
	done | awk '{ s += $1 } END { printf "%.10e", s }'
}
run_case room_rot room_rot.ofd room_rot.ofdx && run_case room_rot_box room_rot_box.ofd room_rot_box.ofdx && {
	awk -v a="$(room_energy "$WORK/room_rot")" -v e="$(room_energy "$WORK/room_rot_box")" 'BEGIN {
		d = 10 * log(a / e) / log(10); ok = (d > -1 && d < 1);
		printf "%-26s %+.2f dB -> %s (|d| <= 1 dB)\n", "room rot FDTD level", d, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
}
# 容積・表面積 : 10 x 8 x 5 m の余りを埋めた 4 つの形を閉形式と比べる (幾何音響は
# 多角形から厳密、FDTD は格子で数えるので ±1.5 %)
#   片流れ : 天井が z = 5 -> 3 (x = 0 -> 10)   V = 320、S = 184 + 8 hypot(10, 2) + 40
#   切妻   : 棟 y = 4, z = 5、軒 z = 3         V = 320、S = 204 + 20 hypot(4, 2)
#   扇形   : 幅 4 -> 8 (x = 0 -> 10)           V = 300、S = 180 + 10 hypot(10, 2)
#   L 字   : 重なり合う 2 つの直方体で隅を埋める V = 340、S = 316
shape_run() {   # shape_run <名前> <geometry 行 1> <行 2 または ''> <role> <V> <S>
	_d="$WORK/room_$1"; mkdir -p "$_d/ga" "$_d/fd"
	{ printf 'OpenFDTD 4 2\ntitle = room %s\nxmesh = 0 50 10\nymesh = 0 40 8\nzmesh = 0 25 5\n' "$1"
	  printf 'geometry = 1 %s\n' "$2"
	  if [ -n "$3" ]; then printf 'geometry = 1 %s\n' "$3"; fi
	  printf 'feed = z 5 4 1 1 0 50\npoint = z 6 4.5 1.2\nend\n'; } > "$_d/ga/a.ofd"
	_f="{ \"geometry\": 1, \"role\": $4 }"
	if [ -n "$3" ]; then _f="$_f, { \"geometry\": 2, \"role\": $4 }"; fi
	printf '{ "acoustic": { "room": { "fill": [ %s ] }, "ga": { "rays": 100, "duration_s": 0.05 } } }\n' "$_f" > "$_d/ga/a.ofdx"
	cp "$_d/ga/a.ofd" "$_d/ga/a.ofdx" "$_d/fd/"
	if "$GA_SOLVER" "$_d/ga" > /dev/null 2>&1 && "$SOLVER" "$_d/fd" > /dev/null 2>&1; then
		chk "room $1 GA V" "$(json_num "$_d/ga/metadata.json" volume_m3)" "$5" 1e-6
		chk "room $1 GA S" "$(json_num "$_d/ga/metadata.json" surface_m2)" "$6" 1e-6
		chk "room $1 FDTD V" "$(json_num "$_d/fd/metadata.json" volume_m3)" "$5" 0.015
		chk "room $1 FDTD S" "$(json_num "$_d/fd/metadata.json" surface_m2)" "$6" 0.015
	else
		say_ng "room $1" " (solver failed)"
	fi
}
shape_run shed "32 0 8 5 5 3 0 10 10" "" 1 320 305.584312220
shape_run gable "31 0 10 0 0 4 3 5 5" "31 0 10 8 8 4 3 5 5" 1 320 293.442719100
shape_run fan "33 0 5 0 10 0 0 0 2" "33 0 5 0 10 0 8 8 6" 2 300 281.980390272
shape_run Lshape "1 6 9 5 8 0 5" "1 7 10 5 8 0 5" 3 340 316
# 直方体で埋めた室 = 小さい直方体の室 : FDTD はビット一致、幾何音響は 1e-6
# (壁ごとに違う吸音率。埋めた側は role 3 = 後壁の吸音率になる)
fillbox() {   # fillbox <dir> <xmesh> <geometry 行 または ''> <room キー または ''>
	mkdir -p "$WORK/$1/fd" "$WORK/$1/ga"
	{ printf 'OpenFDTD 4 2\ntitle = box\nxmesh = 0 %s\nymesh = 0 20 4\nzmesh = 0 15 3\n' "$2"
	  if [ -n "$3" ]; then printf 'geometry = 1 %s\n' "$3"; fi
	  printf 'feed = z 1.1 1.3 1.1 1 0 50\npoint = z 3.7 2.9 1.5\nend\n'; } > "$WORK/$1/fd/a.ofd"
	printf '{ "acoustic": { %s "absorption": [ { "role": 1, "alpha": [0.2] }, { "role": 2, "alpha": [0.1] }, { "role": 3, "alpha": [0.4] }, { "role": 4, "alpha": [0.3] } ], "ga": { "rays": 3000, "scattering": 0.2 } } }\n' \
	    "$4" > "$WORK/$1/fd/a.ofdx"
	cp "$WORK/$1/fd/a.ofd" "$WORK/$1/fd/a.ofdx" "$WORK/$1/ga/"
	"$SOLVER" "$WORK/$1/fd" > /dev/null 2>&1 && "$GA_SOLVER" "$WORK/$1/ga" > /dev/null 2>&1
}
if fillbox room_small "24 4.8" "" "" &&
   fillbox room_filled "30 6" "1 4.8 6 0 4 0 3" '"room": { "fill": [ { "geometry": 1, "role": 3 } ] },'; then
	if cmp -s "$WORK/room_small/fd/rir.wav" "$WORK/room_filled/fd/rir.wav"; then
		say_ok "room box fill FDTD" " (小さい室とビット一致)"
	else
		say_ng "room box fill FDTD"
	fi
	dump "$WORK/room_small/ga/rir.wav" > "$WORK/room_small/r.txt"
	dump "$WORK/room_filled/ga/rir.wav" > "$WORK/room_filled/r.txt"
	rel_l2 "room box fill GA" "$WORK/room_small/r.txt" "$WORK/room_filled/r.txt" 1e-6
else
	say_ng "room box fill" " (solver failed)"
fi
# 異常系 : role なし・存在しない番号・使えない形状 (楕円体)・室が残らない。両ソルバー
_bad=0
for _c in 'norole|1 4.8 6 0 4 0 3|{ "geometry": 1 }' 'noindex|1 4.8 6 0 4 0 3|{ "geometry": 2, "role": 3 }' \
          'ellipsoid|2 5 6 0 4 0 3|{ "geometry": 1, "role": 3 }' 'full|1 0 6 0 4 0 3|{ "geometry": 1, "role": 3 }'; do
	_n=${_c%%|*}; _r=${_c#*|}; _g=${_r%%|*}; _k=${_r#*|}
	if fillbox "room_bad_$_n" "30 6" "$_g" "\"room\": { \"fill\": [ $_k ] },"; then _bad=1; fi
	for _s in "$SOLVER|fd" "$GA_SOLVER|ga"; do
		if "${_s%|*}" "$WORK/room_bad_$_n/${_s#*|}" > /dev/null 2> "$WORK/room_bad_$_n/err.txt" ||
		   ! grep -q "acoustic.room.fill" "$WORK/room_bad_$_n/err.txt"; then
			_bad=1; echo "  $_n (${_s#*|}): not refused with a reason" >&2
		fi
	done
done
if [ "$_bad" -eq 0 ]; then say_ok "room fill bad input exit" " (4 通り x 2 本、理由つき)"; else say_ng "room fill bad input exit"; fi

echo "--- (R) triangle-mesh room (acoustic.room.mesh, both solvers)"
# 室の境界を閉じた三角形メッシュで与える (ADR-0019)。導出は room_mesh.ofd
ga_run room_mesh_g room_mesh.ofd room_mesh.ofdx && ga_run room_mesh_gb room_mesh_box.ofd room_mesh_box.ofdx && {
	d="$WORK/room_mesh_g"; e="$WORK/room_mesh_gb"
	chk "room mesh GA volume" "$(json_num "$d/metadata.json" volume_m3)" 15.36 1e-7
	chk "room mesh GA surface" "$(json_num "$d/metadata.json" surface_m2)" 37.76 1e-7
	chk "room mesh GA images" "$(json_num "$d/metadata.json" image_sources)" 63 0
	dump "$d/rir.wav" | awk 'NR <= 576' > "$d/r.txt"
	dump "$e/rir.wav" | awk 'NR <= 576' > "$e/r.txt"
	rel_l2 "room mesh GA early" "$e/r.txt" "$d/r.txt" 1e-5
	for _r in rir.wav rir_r2.wav rir_r3.wav rir_r4.wav rir_r5.wav rir_r6.wav rir_r7.wav rir_r8.wav; do
		{ dump "$d/$_r"; echo x; dump "$e/$_r"; } |
			awk '$1 == "x" { k = 1; next } { s[k + 0] += $1 * $1 } END { printf "%.6f\n", 10 * log(s[0] / s[1]) / log(10) }'
	done | awk '{ a = ($1 < 0) ? -$1 : $1; if (a > m) m = a; n++ }
		END { ok = (n == 8 && m <= 0.2);
		      printf "%-26s max |d| = %.3f dB (%d points) -> %s (<= 0.2 dB)\n", "room mesh GA level", m, n, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
}
run_case room_mesh room_mesh.ofd room_mesh.ofdx && run_case room_mesh_box room_mesh_box.ofd room_mesh_box.ofdx && {
	d="$WORK/room_mesh"
	chk "room mesh FDTD volume" "$(json_num "$d/metadata.json" volume_m3)" 15.36 1e-7
	chk "room mesh FDTD surface" "$(json_num "$d/metadata.json" surface_m2)" 37.76 1e-7
	awk -v a="$(room_energy "$d")" -v e="$(room_energy "$WORK/room_mesh_box")" 'BEGIN {
		d = 10 * log(a / e) / log(10); ok = (d > -1.5 && d < 1.5);
		printf "%-26s %+.2f dB -> %s (|d| <= 1.5 dB)\n", "room mesh FDTD level", d, ok ? "OK" : "NG"; exit ok ? 0 : 1 }' || status=1
}
# メッシュを作る補助関数 (acoustic.room のキー "mesh": {...} を 1 行で出す)。面は外から
# 見て反時計回り (ソルバーは向きがそろっていれば裏表を問わない)
#   prism_mesh : 平面図を押し出した室。標準入力は反時計回りの頂点 "x y k" (k = その頂点
#     から次の頂点への壁の部位。使わない番号なら壁が抜ける)。1 番目の頂点から全部の
#     頂点が見える形に限る。部位 0 は床、1 は天井、2 以降が壁
prism_mesh() {   # prism_mesh <z0> <z1> <部位の属性 "|" 区切り>
	awk -v z0="$1" -v z1="$2" -v tab="$3" 'BEGIN { n = 0 }
		NF >= 3 { x[n] = $1; y[n] = $2; q[n] = $3; n++ }
		END {
			np = split(tab, at, "|"); printf "\"mesh\": { \"vertices\": [";
			for (i = 0; i < 2 * n; i++) printf "%s%.17g, %.17g, %.17g", (i ? ", " : ""), x[i % n], y[i % n], (i < n) ? z0 : z1;
			printf "], \"parts\": [";
			for (k = 0; k < np; k++) {
				printf "%s{ %s, \"triangles\": [", (k ? ", " : ""), at[k + 1]; s = "";
				if (k == 0) for (i = 1; i < n - 1; i++) { printf "%s0, %d, %d", s, i + 1, i; s = ", " }
				if (k == 1) for (i = 1; i < n - 1; i++) { printf "%s%d, %d, %d", s, n, n + i, n + i + 1; s = ", " }
				if (k >= 2) for (i = 0; i < n; i++) if (q[i] == k) { j = (i + 1) % n;
					printf "%s%d, %d, %d, %d, %d, %d", s, i, j, n + j, i, n + j, n + i; s = ", " }
				printf "] }" }
			printf "] }" }'
}
#   ball_mesh : 球の室 (緯度 nt 段 = 偶数、経度 np 分割)。北半球が 1 番目の部位、南が 2 番目
ball_mesh() {   # ball_mesh <cx> <cy> <cz> <半径> <nt> <np> <部位の属性 "北|南">
	awk -v cx="$1" -v cy="$2" -v cz="$3" -v a="$4" -v nt="$5" -v np="$6" -v tab="$7" '
		function id(i, j) { return (i == 0) ? 0 : (i == nt) ? 1 : 2 + (i - 1) * np + j % np }
		BEGIN {
			pi = atan2(0, -1); split(tab, at, "|");
			printf "\"mesh\": { \"vertices\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g", cx, cy, cz + a, cx, cy, cz - a;
			for (i = 1; i < nt; i++) for (j = 0; j < np; j++) { r = a * sin(pi * i / nt);
				printf ", %.17g, %.17g, %.17g", cx + r * cos(2 * pi * j / np), cy + r * sin(2 * pi * j / np), cz + a * cos(pi * i / nt) }
			printf "], \"parts\": [";
			for (k = 0; k < 2; k++) {
				printf "%s{ %s, \"triangles\": [", (k ? ", " : ""), at[k + 1]; s = "";
				for (i = k * nt / 2; i < (k + 1) * nt / 2; i++) for (j = 0; j < np; j++) {
					if (i < nt - 1) { printf "%s%d, %d, %d", s, id(i, j), id(i + 1, j), id(i + 1, j + 1); s = ", " }
					if (i > 0) { printf "%s%d, %d, %d", s, id(i, j), id(i + 1, j + 1), id(i, j + 1); s = ", " } }
				printf "] }" }
			printf "] }" }'
}
#   ball_vs : その多面体の容積と表面積 (正 np 角形の輪切り = 相似な多角形の角錐台の和)
ball_vs() {   # ball_vs <半径> <nt> <np> -> "V S"
	awk -v p="$PI" -v a="$1" -v nt="$2" -v n="$3" 'BEGIN {
		for (i = 0; i < nt; i++) {
			q = a * sin(p * i / nt); r = a * sin(p * (i + 1) / nt); h = a * (cos(p * i / nt) - cos(p * (i + 1) / nt));
			v += n / 2 * sin(2 * p / n) * h / 3 * (q * q + q * r + r * r);
			s += n * sin(p / n) * (q + r) * sqrt(h * h + (q - r) * (q - r) * cos(p / n) * cos(p / n)) }
		printf "%.12g %.12g\n", v, s }'
}
new_dir() {   # new_dir <dir> : 前回の出力を残さない空の作業ディレクトリ
	rm -rf "${WORK:?}/${1:?}"; mkdir -p "$WORK/$1"
}
same_wav() {   # same_wav <名前> <wav> <wav> <補足>
	if [ -s "$2" ] && cmp -s "$2" "$3"; then say_ok "$1" " ($4)"; else say_ng "$1" " ($4)"; fi
}
# 格子に載る直方体のメッシュ = 小さい直方体の室 (3 x 2.5 x 2 m、dx = 0.125 m — 2 進数で
# 割り切れるので座標に丸めが入らない)。壁ごとに違う吸音率で、メッシュの側は後壁の行に
# わざと違う値を書き、部位の alpha で正す。中に吸音性の障害物。FDTD はビット一致
# (帯域内の周波数依存インピーダンス・角度依存吸音も)、幾何音響は 2 次回折も入れて 1e-6
meshbox() {   # meshbox <dir> <0 = 直方体 / 1 = メッシュ> <room のキー> <acoustic の追加キー> <ga の追加キー、"-" なら FDTD だけ>
	new_dir "$1/fd"; new_dir "$1/ga"
	if [ "$2" -eq 1 ]; then
		_m='xmesh = -0.125 26 3.125\nymesh = -0.125 22 2.625\nzmesh = -0.125 18 2.125'; _w='0.05'
	else
		_m='xmesh = 0 24 3\nymesh = 0 20 2.5\nzmesh = 0 16 2'; _w='0.4, 0.35, 0.3'
	fi
	printf "OpenFDTD 4 2\ntitle = box\n$_m\ngeometry = 1 1 0.625 1.0 1.25 1.75 0.0 0.75\nfeed = z 0.69 0.81 0.69 1 0 50\npoint = z 2.31 1.81 0.94\nend\n" > "$WORK/$1/fd/a.ofd"
	printf '{ "acoustic": { %s "room": { %s }, "absorption": [ { "role": 1, "alpha": [0.2, 0.25, 0.3] }, { "role": 2, "alpha": [0.1, 0.1, 0.2] }, { "role": 3, "alpha": [%s] }, { "role": 4, "alpha": [0.3, 0.2] } ], "obstacles": [ { "geometry": 1, "alpha": [0.5] } ], "ga": { "image_order": 2, "rays": 3000, "scattering": 0%s } } }\n' \
	    "$4" "$3" "$_w" "${5#-}" > "$WORK/$1/fd/a.ofdx"
	cp "$WORK/$1/fd/a.ofd" "$WORK/$1/fd/a.ofdx" "$WORK/$1/ga/"
	"$SOLVER" "$WORK/$1/fd" > /dev/null 2> "$WORK/$1/fd/err.txt" &&
	{ [ "$5" = - ] || "$GA_SOLVER" "$WORK/$1/ga" > /dev/null 2> "$WORK/$1/ga/err.txt"; }
}
mb=$(printf '0 0 2\n3 0 3\n3 2.5 2\n0 2.5 3\n' | prism_mesh 0 2 '"role": 4|"role": 1|"role": 2|"role": 3, "alpha": [0.4, 0.35, 0.3]')
for _c in 'plain||' 'diffr2||, "diffraction": true, "diffraction_order": 2' \
          'fd-imp|"frequency_dependent_impedance": true,|-' 'angle|"angle_dependent_absorption": true,|'; do
	_n=${_c%%|*}; _k=${_c#*|}
	if meshbox "mb_ref_$_n" 0 '' "${_k%|*}" "${_k##*|}" && meshbox "mb_mesh_$_n" 1 "$mb" "${_k%|*}" "${_k##*|}"; then
		if [ "$_n" != diffr2 ]; then
			same_wav "room mesh box FDTD $_n" "$WORK/mb_ref_$_n/fd/rir.wav" "$WORK/mb_mesh_$_n/fd/rir.wav" "小さい室とビット一致"
		fi
		if [ "$_n" != fd-imp ]; then
			dump "$WORK/mb_ref_$_n/ga/rir.wav" > "$WORK/mb_ref_$_n/r.txt"
			dump "$WORK/mb_mesh_$_n/ga/rir.wav" > "$WORK/mb_mesh_$_n/r.txt"
			rel_l2 "room mesh box GA $_n" "$WORK/mb_ref_$_n/r.txt" "$WORK/mb_mesh_$_n/r.txt" 1e-6
		fi
	else
		say_ng "room mesh box $_n" " (solver failed)"
	fi
done
# キーが null = 無いのと同じ
if meshbox mb_null 0 '"mesh": null' '' '' && cmp -s "$WORK/mb_null/fd/rir.wav" "$WORK/mb_ref_plain/fd/rir.wav" &&
   cmp -s "$WORK/mb_null/ga/rir.wav" "$WORK/mb_ref_plain/ga/rir.wav"; then
	say_ok "room mesh null" " (両ソルバーともキーなしとビット一致)"
else
	say_ng "room mesh null"
fi
# 部位の散乱係数 (幾何音響だけのキー) = 同じ値を吸音率の行 (role 3) に書いたもの
new_dir ps_row; new_dir ps_part
cp "$WORK/mb_mesh_plain/ga/a.ofd" "$WORK/ps_row/"; cp "$WORK/mb_mesh_plain/ga/a.ofd" "$WORK/ps_part/"
sed 's/"alpha": \[0.05\]/"alpha": [0.05], "scattering": 0.4/' "$WORK/mb_mesh_plain/ga/a.ofdx" > "$WORK/ps_row/a.ofdx"
sed 's/"role": 3, "alpha": \[0.4/"role": 3, "scattering": 0.4, "alpha": [0.4/' "$WORK/mb_mesh_plain/ga/a.ofdx" > "$WORK/ps_part/a.ofdx"
if "$GA_SOLVER" "$WORK/ps_row" > /dev/null 2>&1 && "$GA_SOLVER" "$WORK/ps_part" > /dev/null 2>&1 &&
   cmp -s "$WORK/ps_row/rir.wav" "$WORK/ps_part/rir.wav" && ! cmp -s "$WORK/ps_row/rir.wav" "$WORK/mb_mesh_plain/ga/rir.wav"; then
	say_ok "room mesh part scattering" " (吸音率の行に書いた値とビット一致)"
else
	say_ng "room mesh part scattering"
fi
# L 字の室 : メッシュ = 埋め草 (acoustic.room.fill)。FDTD はビット一致。幾何音響は像の数と
# 波形 : 埋め草の面が壁に重なっていても、実在する像を落とさない (受音点 r2 が番人)
lroom() {   # lroom <dir> <xyz のメッシュ範囲 "|" 区切り> <geometry 行 または ''> <room のキー>
	new_dir "$1/fd"; new_dir "$1/ga"
	{ printf 'OpenFDTD 4 2\ntitle = L-shaped room\nxmesh = %s\nymesh = %s\nzmesh = %s\n' "${2%%|*}" "$(echo "$2" | cut -d'|' -f2)" "${2##*|}"
	  if [ -n "$3" ]; then printf 'geometry = 1 %s\n' "$3"; fi
	  printf 'feed = z 4.15 0.85 0.7 1 0 50\npoint = z 1.1 3.3 0.77 # r1\npoint = z 4.55 1.6 1.04 # r2\npoint = z 1.53 1.3 1.2 # r3\nend\n'; } > "$WORK/$1/fd/a.ofd"
	printf '{ "acoustic": { "room": { %s }, "absorption": [ { "role": 1, "alpha": [0.15] }, { "role": 2, "alpha": [0.3] }, { "role": 3, "alpha": [0.25] }, { "role": 4, "alpha": [0.1] } ], "ga": { "image_order": 3, "rays": 3000, "scattering": 0 } } }\n' "$4" > "$WORK/$1/fd/a.ofdx"
	cp "$WORK/$1/fd/a.ofd" "$WORK/$1/fd/a.ofdx" "$WORK/$1/ga/"
	"$SOLVER" "$WORK/$1/fd" > /dev/null 2>&1 && "$GA_SOLVER" "$WORK/$1/ga" > /dev/null 2>&1
}
lm=$(printf '0 0 2\n5 0 3\n5 2 3\n3 2 3\n3 4 2\n0 4 3\n' | prism_mesh 0 2 '"role": 4|"role": 1|"role": 2|"role": 3')
if lroom lr_fill '0 40 5|0 32 4|0 16 2' '1 3 5 2 4 0 2' '"fill": [ { "geometry": 1, "role": 3 } ]' &&
   lroom lr_mesh '-0.125 42 5.125|-0.125 34 4.125|-0.125 18 2.125' '' "$lm"; then
	same_wav "room mesh L FDTD" "$WORK/lr_fill/fd/rir_r1.wav" "$WORK/lr_mesh/fd/rir_r1.wav" "埋め草の室とビット一致"
	a=$(grep -o '"image_sources": [0-9]*' "$WORK/lr_fill/ga/metadata.json" | tr -dc '0-9\n' | tr '\n' ' ')
	b=$(grep -o '"image_sources": [0-9]*' "$WORK/lr_mesh/ga/metadata.json" | tr -dc '0-9\n' | tr '\n' ' ')
	if [ -n "$a" ] && [ "$a" = "$b" ]; then
		say_ok "room mesh L GA images" " (埋め草の室と同じ : $a)"
	else
		say_ng "room mesh L GA images" " (fill $a / mesh $b)"
	fi
	for _r in r1 r2 r3; do
		dump "$WORK/lr_fill/ga/rir_$_r.wav" > "$WORK/lr_fill/$_r.txt"
		dump "$WORK/lr_mesh/ga/rir_$_r.wav" > "$WORK/lr_mesh/$_r.txt"
		rel_l2 "room mesh L GA $_r" "$WORK/lr_fill/$_r.txt" "$WORK/lr_mesh/$_r.txt" 1e-6
	done
else
	say_ng "room mesh L" " (solver failed)"
fi
# 床に角錐台の台がある室 : 台を室の形としてメッシュで彫る = 直方体の室に、同じ材質の
# 障害物 (shape 43) を置く。穴の開いた床と台形の面の中に反射点があるかの判定と、斜めの面・
# 入り隅の遮蔽を、独立に書いてある障害物の側 (多角形の内外と凸多面体の交差) と突き合わせる。
# 受音球の半径の既定は容積から決まる (普通の障害物は容積から引かない) ので、同じ値を書く
pedestal() {   # pedestal <dir> <xyz のメッシュ範囲 "|" 区切り> <geometry 行 または ''> <acoustic のキー> [<ga の追加キー>]
	new_dir "$1"
	{ printf 'OpenFDTD 4 2\ntitle = room with a pedestal\nxmesh = %s\nymesh = %s\nzmesh = %s\n' "${2%%|*}" "$(echo "$2" | cut -d'|' -f2)" "${2##*|}"
	  if [ -n "$3" ]; then printf 'geometry = 1 %s\n' "$3"; fi
	  printf 'feed = z 0.7 0.6 1.7 1 0 50\npoint = z 3.4 2.6 1.4 # r1\npoint = z 0.5 2.4 1.2 # r2\npoint = z 3.3 0.5 0.6 # r3\npoint = z 1.1 0.4 0.9 # r4\nend\n'; } > "$WORK/$1/a.ofd"
	printf '{ "acoustic": { %s, "absorption": [ { "role": 1, "alpha": [0.15] }, { "role": 2, "alpha": [0.3] }, { "role": 3, "alpha": [0.3] }, { "role": 4, "alpha": [0.1] } ], "ga": { "image_order": 3, "rays": 3000, "receiver_radius_m": 0.3, "duration_s": 0.4, "scattering": 0%s } } }\n' "$4" "${5:-}" > "$WORK/$1/a.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2>&1 || return 1
	for _r in r1 r2 r3 r4; do dump "$WORK/$1/rir_$_r.wav"; done > "$WORK/$1/r.txt"
	grep -o '"image_sources": [0-9]*' "$WORK/$1/metadata.json" | tr -dc '0-9\n' | tr '\n' ' ' > "$WORK/$1/n.txt"
}
# 頂点は 0-3 床の隅、4-7 天井の隅、8-11 台の下端、12-15 台の上端 (どれも x+ へ回る順)
pm=$(awk 'BEGIN { split("0 0 4 0 4 3 0 3", o, " "); split("1.2 0.9 2.6 0.9 2.6 2.1 1.2 2.1", p, " "); split("1.5 1.2 2.3 1.2 2.3 1.8 1.5 1.8", q, " ");
	printf "\"room\": { \"mesh\": { \"vertices\": [";
	for (k = 0; k < 4; k++) for (i = 1; i <= 4; i++)
		printf "%s%s, %s, %s", (k || i > 1 ? ", " : ""), (k < 2) ? o[2*i-1] : (k == 2) ? p[2*i-1] : q[2*i-1],
		       (k < 2) ? o[2*i] : (k == 2) ? p[2*i] : q[2*i], (k == 1) ? 2.5 : (k == 3) ? 0.8 : 0;
	printf "], \"parts\": [ { \"role\": 4, \"triangles\": [12, 14, 13, 12, 15, 14";
	for (i = 0; i < 4; i++) { j = (i + 1) % 4;
		printf ", %d, %d, %d, %d, %d, %d, %d, %d, %d, %d, %d, %d", i, 8+j, j, i, 8+i, 8+j, 8+i, 12+j, 8+j, 8+i, 12+i, 12+j }
	printf "] }, { \"role\": 1, \"triangles\": [4, 5, 6, 4, 6, 7] }, { \"role\": 2, \"triangles\": [";
	for (i = 0; i < 4; i++) { j = (i + 1) % 4; printf "%s%d, %d, %d, %d, %d, %d", (i ? ", " : ""), i, j, 4+j, i, 4+j, 4+i }
	printf "] } ] } }" }')
if pedestal pd_obs '0 32 4|0 24 3|0 20 2.5' '43 0 0.8 1.9 1.5 1.4 1.2 0.8 0.6' '"obstacles": [ { "geometry": 1, "alpha": [0.1] } ]' &&
   pedestal pd_mesh '-0.125 34 4.125|-0.125 26 3.125|-0.125 22 2.625' '' "$pm"; then
	if [ -s "$WORK/pd_obs/n.txt" ] && cmp -s "$WORK/pd_obs/n.txt" "$WORK/pd_mesh/n.txt"; then
		say_ok "room mesh pedestal images" " (障害物を置いた室と同じ : $(cat "$WORK/pd_obs/n.txt"))"
	else
		say_ng "room mesh pedestal images" " (obstacle $(cat "$WORK/pd_obs/n.txt") / mesh $(cat "$WORK/pd_mesh/n.txt"))"
	fi
	rel_l2 "room mesh pedestal GA" "$WORK/pd_obs/r.txt" "$WORK/pd_mesh/r.txt" 1e-6
else
	say_ng "room mesh pedestal" " (solver failed)"
fi
# 室の稜線での回折 (acoustic.ga.diffraction_room_edges)。導出は room_edge.ofd / room_edge2.ofd
edge_var() {   # edge_var <dir> <元のケース> <ofd の sed 式> <ofdx の sed 式>
	new_dir "$1"
	sed "$3" "$SRC/$2.ofd" > "$WORK/$1/a.ofd"; sed "$4" "$SRC/$2.ofdx" > "$WORK/$1/a.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2> "$WORK/$1/err.txt"
}
ga_run room_edge room_edge.ofd room_edge.ofdx && {
	d="$WORK/room_edge"
	for _r in deep lit shadow; do dump "$d/rir_$_r.wav" > "$d/$_r.txt"; done
	for f in 1000 2000 4000; do
		chk "room edge GTD $f Hz" "$(ga_mag "$d/deep.txt" $f)" "$(gtd_mag 2 30 3 255 270 $f)" 0.02
	done
	for f in 500 4000; do
		chk "room edge continuity $f Hz" "$(ga_mag "$d/shadow.txt" $f)" "$(ga_mag "$d/lit.txt" $f)" 0.02
	done
	chk "room edge count" "$(json_num "$d/metadata.json" diffraction_room_edges)" 1 0
	if edge_var re_swap room_edge 's/^feed = z 10.267949192 13.000000000/feed = z 12.776457135 9.102222521/; s/^point = z 12.776457135 9.102222521/point = z 10.267949192 13.000000000/' ''; then
		dump "$WORK/re_swap/rir_deep.wav" > "$WORK/re_swap/r.txt"
		rel_l2 "room edge reciprocity" "$d/deep.txt" "$WORK/re_swap/r.txt" 1e-6
	else
		say_ng "room edge reciprocity" " (solver failed)"
	fi
	# 既定 : キーを省略すると、false と同じ = 回折の指定が無いのと同じ (角の影は無音)
	if edge_var re_none room_edge '' 's/, "diffraction_room_edges": true//' &&
	   edge_var re_false room_edge '' 's/"diffraction_room_edges": true/"diffraction_room_edges": false/' &&
	   edge_var re_off room_edge '' 's/"diffraction": true/"diffraction": false/' &&
	   cmp -s "$WORK/re_none/rir_lit.wav" "$WORK/re_false/rir_lit.wav" &&
	   cmp -s "$WORK/re_none/rir_lit.wav" "$WORK/re_off/rir_lit.wav" &&
	   grep -q "point #1 received no energy" "$WORK/re_none/solver.log" &&
	   grep -q "warning: acoustic.ga.diffraction_room_edges needs diffraction = true" "$WORK/re_off/solver.log"; then
		say_ok "room edge opt-in" " (省略 = false = 回折なし、ビット一致)"
	else
		say_ng "room edge opt-in"
	fi
}
ga_run room_edge2 room_edge2.ofd room_edge2.ofdx && ga_run room_edge2_box room_edge2_box.ofd room_edge2_box.ofdx && {
	d="$WORK/room_edge2"; e="$WORK/room_edge2_box"
	chk "room edge 2 count" "$(json_num "$d/metadata.json" diffraction_room_edges)" 16 0
	for _r in r1 r2; do
		dump "$d/rir_$_r.wav" > "$d/$_r.txt"; dump "$e/rir_$_r.wav" > "$e/$_r.txt"
		for f in 125 500 2000 4000; do
			chk "room edge 2 $_r $f Hz" "$(ga_mag "$d/$_r.txt" $f)" "$(ga_mag "$e/$_r.txt" $f)" 0.01
		done
	done
	if edge_var re2_swap room_edge2 's/^feed = z 2.357075192 3.107706747 2.664965565/feed = z 6.299417444 5.379210026 2.944626813/; s/^point = z 6.299417444 5.379210026 2.944626813/point = z 2.357075192 3.107706747 2.664965565/; /# r2$/d' '' &&
	   dump "$WORK/re2_swap/rir_r1.wav" > "$WORK/re2_swap/r.txt"; then
		# 3 次は刻みが音源側と受音点側で対称でないので、丸めの幅では一致しない
		# (障害物で置いた同じ形でも 2.3e-4。2 次までは 1e-16)。1e-3 = 0.01 dB
		rel_l2 "room edge 2 reciprocity" "$d/r1.txt" "$WORK/re2_swap/r.txt" 1e-3
	else
		say_ng "room edge 2 reciprocity" " (solver failed)"
	fi
	cp "$d/rir_r2.wav" "$d/first.wav"
	if OMP_NUM_THREADS=1 "$GA_SOLVER" "$d" > /dev/null 2>&1 && cmp -s "$d/first.wav" "$d/rir_r2.wav" &&
	   OMP_NUM_THREADS=4 "$GA_SOLVER" "$d" > /dev/null 2>&1 && cmp -s "$d/first.wav" "$d/rir_r2.wav"; then
		say_ok "room edge 2 determinism" " (1 / 4 スレッド・再実行がビット一致)"
	else
		say_ng "room edge 2 determinism"
	fi
}
# 斜めの面 (角錐台の台) と、壁・床・台の面での反射を前後に含む 1 次回折 : 台を彫った室 =
# 同じ直方体のメッシュの室に台を障害物で置いたもの (どちらもキーは true — 位置の微小な
# ずらしを同じにするため)。台の稜線は 8 本。床との凹んだ角は 180 度 / 整数でないので log に出る
pb=$(printf '0 0 2\n4 0 2\n4 3 2\n0 3 2\n' | prism_mesh 0 2.5 '"role": 4|"role": 1|"role": 2')
pr='-0.125 34 4.125|-0.125 26 3.125|-0.125 22 2.625'
pk=', "diffraction": true, "diffraction_room_edges": true'
if pedestal pd_dobs "$pr" '43 0 0.8 1.9 1.5 1.4 1.2 0.8 0.6' "\"room\": { $pb }, \"obstacles\": [ { \"geometry\": 1, \"alpha\": [0.1] } ]" "$pk" &&
   pedestal pd_dmesh "$pr" '' "$pm" "$pk" && pedestal pd_dnone "$pr" '' "$pm" ', "diffraction": true'; then
	chk "room edge pedestal count" "$(json_num "$WORK/pd_dmesh/metadata.json" diffraction_room_edges)" 8 0
	rel_l2 "room edge pedestal GA" "$WORK/pd_dobs/r.txt" "$WORK/pd_dmesh/r.txt" 1e-5
	# 面の吸音も同じ : 室の面の材質と障害物の材質が、同じ回折になる
	pa="$pk, \"diffraction_absorption\": true"
	if pedestal pd_aobs "$pr" '43 0 0.8 1.9 1.5 1.4 1.2 0.8 0.6' "\"room\": { $pb }, \"obstacles\": [ { \"geometry\": 1, \"alpha\": [0.1] } ]" "$pa" &&
	   pedestal pd_amesh "$pr" '' "$pm" "$pa" && ! cmp -s "$WORK/pd_amesh/r.txt" "$WORK/pd_dmesh/r.txt"; then
		rel_l2 "room edge pedestal absorb" "$WORK/pd_aobs/r.txt" "$WORK/pd_amesh/r.txt" 1e-5
	else
		say_ng "room edge pedestal absorb" " (solver failed / 吸音が効かない)"
	fi
	if grep -q "4 inner corner(s) of the room mesh" "$WORK/pd_dmesh/solver.log" && cmp -s "$WORK/pd_dnone/r.txt" "$WORK/pd_mesh/r.txt"; then
		say_ok "room edge pedestal log" " (対象外の凹んだ角を数える。キー無しは回折なしと同じ)"
	else
		say_ng "room edge pedestal log"
	fi
else
	say_ng "room edge pedestal" " (solver failed)"
fi
# 決定性 : 凹んだ室に衝立 (1 次回折) と拡散反射を入れて、1 / 4 スレッドと再実行
for _s in "$SOLVER|fd|FDTD" "$GA_SOLVER|ga|GA"; do
	_n="lr_scr/$(echo "$_s" | cut -d'|' -f2)"; new_dir "$_n"; d="$WORK/$_n"
	awk '/^feed/ { print "geometry = 1 1 1.5 3.25 1.5 1.625 0 1.25" } { print }' "$WORK/lr_mesh/ga/a.ofd" > "$d/a.ofd"
	sed 's/"scattering": 0/"scattering": 0.3, "diffraction": true/' "$WORK/lr_mesh/ga/a.ofdx" > "$d/a.ofdx"
	if OMP_NUM_THREADS=1 "${_s%%|*}" "$d" > /dev/null 2>&1 && cp "$d/rir_r2.wav" "$d/t1.wav" &&
	   OMP_NUM_THREADS=4 "${_s%%|*}" "$d" > /dev/null 2>&1 && cp "$d/rir_r2.wav" "$d/t4.wav" &&
	   "${_s%%|*}" "$d" > /dev/null 2>&1 && cmp -s "$d/t1.wav" "$d/t4.wav" && cmp -s "$d/t1.wav" "$d/rir_r2.wav"; then
		say_ok "room mesh determinism ${_s##*|}" " (1 / 4 スレッド・再実行がビット一致)"
	else
		say_ng "room mesh determinism ${_s##*|}"
	fi
done
# 曲がった壁の反射 = 曲面鏡 : 音源 (壁から s = 6 m) と受音点 (r = 3 m) を同じ法線の上に
# 置く。曲率半径 rho = 10 m の円筒面は E = 1/((4 pi)^2 (s + r) |s + r -+ 2 s r/rho|)、球面は
# E = 1/(4 pi (s + r - 2 s r/rho))^2 (- は凹面、+ は凸面。導出は ga_convex.ofd)。5 度ごとに
# 割った三角形を "smooth" にし、ほかの面は部位の alpha = 1 で消す。t = (s + r)/c +- 8 ms の
# 2 乗和を比べ、±5 % (レイ 50 万本での実測は ±1 %)。平らな面なら E = 1/(4 pi 9)^2 =
# 凹面の 0.6 倍・凸面の 1.4 倍・球面の 0.36 倍。頂点の法線の平均を誤ると、位置によって
# ±15 % 揺れる
curved() {   # curved <dir> <メッシュ範囲 "x|y|z"> <feed> <point> <mesh> <ga のキー>
	new_dir "$1"
	printf 'OpenFDTD 4 2\ntitle = curved wall\nxmesh = %s\nymesh = %s\nzmesh = %s\nfeed = z %s 1 0 50\npoint = z %s\nend\n' \
	    "${2%%|*}" "$(echo "$2" | cut -d'|' -f2)" "${2##*|}" "$3" "$4" > "$WORK/$1/a.ofd"
	printf '{ "acoustic": { "room": { %s }, "ga": { "scattering": 0, "air_absorption": false, "duration_s": 0.04, %s } } }\n' "$5" "$6" > "$WORK/$1/a.ofdx"
	"$GA_SOLVER" "$WORK/$1" > /dev/null 2> "$WORK/$1/err.txt"
}
CV_ATTR='"role": 4, "alpha": [1]|"role": 1, "alpha": [1]|"role": 2, "alpha": [1]|"role": 3, "alpha": [0], "smooth": true'
CV_GA='"image_order": 1, "rays": 500000, "receiver_radius_m": 0.75'
cv_in=$(awk 'BEGIN { d = atan2(0, -1) / 180; print -2, -10 * sin(25 * d), 2;
	for (i = -5; i < 5; i++) print 10 * cos(5 * i * d), 10 * sin(5 * i * d), 3;
	print 10 * cos(25 * d), 10 * sin(25 * d), 2; print -2, 10 * sin(25 * d), 2 }' | prism_mesh 0 8 "$CV_ATTR")
cv_out=$(awk 'BEGIN { d = atan2(0, -1) / 180; print 18, -10 * sin(25 * d), 2; print 18, 10 * sin(25 * d), 2;
	for (i = 5; i > -5; i--) print 10 * cos(5 * i * d), 10 * sin(5 * i * d), 3;
	print 10 * cos(25 * d), -10 * sin(25 * d), 2 }' | prism_mesh 0 8 "$CV_ATTR")
cv_ball=$(ball_mesh 0 0 0 10 36 72 '"role": 1, "alpha": [0], "smooth": true|"role": 4, "alpha": [1]')
ball_run() {   # ball_run <dir> <mesh> <ga のキー> : 半径 10 m の球 (音源と受音点は中心から 4 m と 7 m)
	curved "$1" '-11 44 11|-11 44 11|-11 44 11' '2.8793 1.0480 2.5712' '5.0389 1.8340 4.4995' "$2" "$3"
}
curved cv_in '-3 28 11|-6 24 6|-1 20 9' '3.9982 0.1187 3.9' '6.9969 0.2077 3.9' "$cv_in" "$CV_GA" || true
curved cv_out '8 22 19|-6 24 6|-1 20 9' '15.993 0.4747 3.9' '12.994 0.3857 3.9' "$cv_out" "$CV_GA" || true
ball_run cv_ball "$cv_ball" "$CV_GA" || true
for _c in 'cv_in|concave wall|48.6' 'cv_out|convex wall|113.4' 'cv_ball|dome|29.16'; do
	_n=${_c%%|*}; _t=$(echo "$_c" | cut -d'|' -f2)
	if [ -s "$WORK/$_n/rir.wav" ]; then
		e=$(dump "$WORK/$_n/rir.wav" | awk '{ t = (NR - 1) / 48000 - 9 / 343; if (t > -0.008 && t < 0.008) s += $1 * $1 } END { printf "%.8e", s }')
		chk "room mesh $_t" "$e" "$(awk -v p="$PI" -v q="${_c##*|}" 'BEGIN { printf "%.8e", 1 / (16 * p * p * q) }')" 0.05
	else
		say_ng "room mesh $_t" " (solver failed)"
	fi
done
if [ -s "$WORK/cv_ball/metadata.json" ]; then
	e=$(ball_vs 10 36 72)
	chk "room mesh ball volume" "$(json_num "$WORK/cv_ball/metadata.json" volume_m3)" "${e% *}" 1e-6
	chk "room mesh ball surface" "$(json_num "$WORK/cv_ball/metadata.json" surface_m2)" "${e#* }" 1e-6
fi
# 曲面を平らな面のまま渡すと像の候補が爆発する : image_order を下げて log と metadata に
# 書く。"smooth" の付け忘れと、粗い smooth (隣との角度 > 10 度) にも warning。ちょうど
# 10 度ごとに割った曲面には、丸めで超えても warning を出さない
if ball_run cv_flat "$(ball_mesh 0 0 0 10 36 72 '"role": 1, "alpha": [0.1]|"role": 4, "alpha": [0.1]')" '"image_order": 3, "rays": 100' &&
   ball_run cv_coarse "$(ball_mesh 0 0 0 10 12 24 '"role": 1, "smooth": true|"role": 4, "smooth": true')" '"rays": 100' &&
   ball_run cv_ten "$(ball_mesh 0 0 0 10 18 36 '"role": 1, "smooth": true|"role": 4, "smooth": true')" '"rays": 100'; then
	a=$(json_num "$WORK/cv_flat/metadata.json" image_order); b=$(json_num "$WORK/cv_flat/metadata.json" image_order_requested)
	if [ "$a" -lt 3 ] && [ "$b" = 3 ] && grep -q "warning.*image_order" "$WORK/cv_flat/solver.log" &&
	   grep -q 'warning.*"smooth": true' "$WORK/cv_flat/solver.log" && grep -q "warning.*too coarse" "$WORK/cv_coarse/solver.log" &&
	   ! grep -q "too coarse" "$WORK/cv_ten/solver.log"; then
		say_ok "room mesh warnings" " (image_order $b -> $a、smooth の付け忘れ、粗い曲面)"
	else
		say_ng "room mesh warnings" " (image_order $b -> $a)"
	fi
else
	say_ng "room mesh warnings" " (solver failed)"
fi
# FDTD の共鳴 = ベッセル関数の閉形式 : 円柱の室 (半径 3 m、正 64 角形で断面積を円に合わせる、
# 高さ 0.6 m、上下は剛) と球の室 (半径 2 m、体積を合わせる)。側面は alpha = 0.2 (zeta =
# 17.944)。f = x c / (2 pi a)、x は J'_m の零点 1.84118 (m = 1)、3.05424 (2)、3.83171 (0) /
# 球ベッセル j'_l の零点 2.08158 (l = 1)、3.34209 (2)、4.49341 (0)。減衰は壁の損失の 1 次の
# 摂動で sigma = c/(a zeta) / (1 - m^2/x^2)、球は / (1 - l(l+1)/x^2)。0.1 s (球は 0.04 s)
# ずらした 2 つの Hann 窓の DFT の比 (大きさ = exp(-sigma T)、位相の進み = 2 pi f T) を、
# 受音点 6 つの最小 2 乗で求める。許容は周波数 ±2 %、減衰 ±5 % (格子の置き方を変えた実測は
# -1.1..+0.1 %、-1.3..+1.8 %)。階段になった面積を補正しないと、減衰は +27..+56 %
curvedfd() {   # curvedfd <dir> <x, y のセル数> <x, y [m]> <z のメッシュ範囲> <feed> <points "|" 区切り> <mesh>
	new_dir "$1"
	{ printf 'OpenFDTD 4 2\ntitle = curved room\nxmesh = 0 %d %s\nymesh = 0 %d %s\nzmesh = 0 %s\nfeed = z %s 1 0 50\n' "$2" "$3" "$2" "$3" "$4" "$5"
	  echo "$6" | tr '|' '\n' | awk '{ print "point = z " $0 " # r" NR }'; echo end; } > "$WORK/$1/a.ofd"
	printf '{ "acoustic": { "room": { %s } } }\n' "$7" > "$WORK/$1/a.ofdx"
	"$SOLVER" "$WORK/$1" > /dev/null 2> "$WORK/$1/err.txt"
}
modal() {   # modal <名前> <dir> <窓の長さ [s]> <ずらし [s]> <"f sigma" の並び "|" 区切り>
	for _r in rir.wav rir_r2.wav rir_r3.wav rir_r4.wav rir_r5.wav rir_r6.wav; do dump "$WORK/$2/$_r"; echo x; done |
	awk -v lb="$1" -v fs="$(json_num "$WORK/$2/metadata.json" sample_rate)" -v tw="$3" -v hop="$4" -v tab="$5" '
		function mx(a, b) { b = (b < 0) ? -b : b; return (b > a) ? b : a }
		BEGIN { pi = atan2(0, -1); nm = split(tab, a, "|"); h = int(hop * fs + 0.5); n = int(tw * fs + 0.5); i0 = int(0.03 * fs);
			for (k = 1; k <= nm; k++) { split(a[k], b, " "); f[k] = b[1]; sg[k] = b[2] } }
		$1 == "x" {
			for (k = 1; k <= nm; k++) { w = 2 * pi * f[k] / fs; p = q = u = v = 0;
				for (i = 0; i < n; i++) { g = 0.5 - 0.5 * cos(2 * pi * (i + 0.5) / n); c = g * cos(w * i); s = g * sin(w * i);
					p += c * x[i0 + i]; q -= s * x[i0 + i]; u += c * x[i0 + h + i]; v -= s * x[i0 + h + i] }
				re[k] += u * p + v * q; im[k] += v * p - u * q; e[k] += p * p + q * q }
			j = 0; next }
		{ x[j++] = $1 }
		END { T = h / fs;
			for (k = 1; k <= nm; k++) { r = re[k] / e[k]; y = im[k] / e[k];
				ph = atan2(y, r) - 2 * pi * f[k] * T; while (ph > pi) ph -= 2 * pi; while (ph < -pi) ph += 2 * pi;
				df = 100 * ph / (2 * pi * T * f[k]); ds = 100 * (-log(sqrt(r * r + y * y)) / T / sg[k] - 1);
				mf = mx(mf, df); ms = mx(ms, ds); lf = lf sprintf(" %+.2f", df); ls = ls sprintf(" %+.2f", ds) }
			printf "%-26s df =%s %% -> %s (<= 2 %%)\n", lb " f", lf, (mf <= 2) ? "OK" : "NG";
			printf "%-26s d =%s %% -> %s (<= 5 %%)\n", lb " decay", ls, (ms <= 5) ? "OK" : "NG";
			exit (mf <= 2 && ms <= 5) ? 0 : 1 }' || status=1
}
cy=$(awk 'BEGIN { p = atan2(0, -1); n = 64; r = 3 * sqrt(2 * p / n / sin(2 * p / n));
	for (i = 0; i < n; i++) print 3.2131 + r * cos(2 * p * (i + 0.5) / n), 3.1923 + r * sin(2 * p * (i + 0.5) / n), 2 }' |
	prism_mesh 0.1 0.7 '"role": 4, "alpha": [0]|"role": 1, "alpha": [0]|"role": 2, "alpha": [0.2]')
sp=$(ball_mesh 2.2131 2.1923 2.2049 "$(ball_vs 1 24 48 | awk -v p="$PI" '{ printf "%.17g", 2 * exp(log(4 * p / 3 / $1) / 3) }')" 24 48 '"role": 1, "alpha": [0.2]|"role": 4, "alpha": [0.2]')
if curvedfd room_cyl 64 6.4 '8 0.8' '4.33 3.91 0.4' '1.3 4.0 0.4|3.6 1.0 0.4|5.3 2.0 0.4|2.5 2.3 0.4|3.4 3.35 0.4|2.1 5.3 0.4' "$cy" &&
   curvedfd room_sph 44 4.4 '44 4.4' '2.95 2.69 2.58' '1.08 2.84 2.6|2.52 0.68 2.76|3.08 1.24 1.24|1.64 1.48 3.4|2.36 2.32 1.96|1.32 3.08 1.24' "$sp"; then
	modal "room mesh cylinder" room_cyl 0.4 0.1 '33.5035 9.0376|55.5771 11.1547|69.7245 6.3716'
	modal "room mesh sphere" room_sph 0.2 0.04 '56.8168 17.7507|91.2227 20.6500|122.6479 9.5574'
else
	say_ng "room mesh resonance" " (solver failed)"
fi
# 薄い仕切り : 2 cm の壁をはさむ 2 つの箱 (格子は 0.125 m)。FDTD は 1 セルより薄い壁を
# 剛な面で閉じるので、隣の箱には音がまったく届かない。幾何音響も壁で遮られる
tr2=$(awk 'BEGIN { split("0 1.49 0 1.5 0 1.25|1.51 3 0 1.5 0 1.25", b, "|"); printf "\"mesh\": { \"vertices\": [";
	for (k = 1; k <= 2; k++) { split(b[k], q, " "); for (i = 0; i < 8; i++)
		printf "%s%s, %s, %s", (k + i > 1 ? ", " : ""), q[1 + i % 2], q[3 + int(i / 2) % 2], q[5 + int(i / 4)] }
	n = split("0 3 1 0 2 3 4 5 7 4 7 6 0 1 5 0 5 4 2 7 3 2 6 7 0 6 2 0 4 6 1 3 7 1 7 5", t, " ");
	printf "], \"parts\": [ { \"role\": 2, \"triangles\": [";
	for (k = 0; k < 2; k++) for (i = 1; i <= n; i++) printf "%s%d", (k + i > 1 ? ", " : ""), t[i] + 8 * k; printf "] } ] }" }')
for _s in "$SOLVER|fd|FDTD" "$GA_SOLVER|ga|GA"; do
	_t=${_s##*|}; _n="two_rooms/$(echo "$_s" | cut -d'|' -f2)"; new_dir "$_n"; d="$WORK/$_n"
	printf 'OpenFDTD 4 2\ntitle = two rooms\nxmesh = -0.125 26 3.125\nymesh = -0.125 14 1.625\nzmesh = -0.125 12 1.375\nfeed = z 0.4 0.5 0.6 1 0 50\npoint = z 1.2 1.1 0.8 # r1\npoint = z 1.8 1.1 0.8 # r2\nend\n' > "$d/a.ofd"
	printf '{ "acoustic": { "room": { %s }, "absorption": [ { "role": 2, "alpha": [0.3] } ], "ga": { "rays": 5000 } } }\n' "$tr2" > "$d/a.ofdx"
	if "${_s%%|*}" "$d" > /dev/null 2> "$d/err.txt"; then
		e=$(for _r in r1 r2; do dump "$d/rir_$_r.wav" | awk '{ s += $1 * $1 } END { printf "%.6e ", s }'; done)
		if [ "$(echo "$e" | awk '{ print ($1 > 0 && $2 == 0) }')" = 1 ] && grep -q "warning.*2 separate spaces" "$d/solver.log" &&
		   { [ "$_t" = GA ] || [ "$(json_num "$d/metadata.json" thin_wall_faces)" = 120 ]; }; then
			say_ok "room mesh thin wall $_t" " (厚さ 2 cm の壁の向こうは 0、2 部屋の warning)"
		else
			say_ng "room mesh thin wall $_t" " (energy $e)"
		fi
	else
		say_ng "room mesh thin wall $_t" " (solver failed)"
	fi
done
# 異常系 : 両ソルバーとも理由を書いて非零終了し、rir.wav を作らない
bad_room() {   # bad_room <名前> <理由に含まれる言葉> <acoustic.room のキー> [<.ofd を変える sed 式>]
	_bad=''
	for _s in "$SOLVER|fd" "$GA_SOLVER|ga"; do
		_n="mb_bad_$1/${_s#*|}"; new_dir "$_n"; d="$WORK/$_n"
		sed "${4:-}" "$WORK/mb_mesh_plain/fd/a.ofd" > "$d/a.ofd"
		printf '{ "acoustic": { "room": { %s } } }\n' "$3" > "$d/a.ofdx"
		if "${_s%|*}" "$d" > /dev/null 2> "$d/err.txt"; then _bad="$_bad ${_s#*|}: accepted;"
		elif [ -f "$d/rir.wav" ] || ! grep -q "$2" "$d/err.txt"; then _bad="$_bad ${_s#*|}: $(cat "$d/err.txt");"; fi
	done
	if [ -z "$_bad" ]; then say_ok "room mesh bad $1" " (両ソルバーとも非零終了 : $2)"; else say_ng "room mesh bad $1" " ($_bad)"; fi
}
mbx() { printf "$1" | prism_mesh 0 2 '"role": 4|"role": 1|"role": 2|"role": 3'; }
bad_room open 'mesh is not closed' "$(mbx '0 0 2\n3 0 3\n3 2.5 9\n0 2.5 3\n')"
bad_room flipped 'not oriented consistently' "$(echo "$mb" | sed 's/\[0, 2, 1/[0, 1, 2/')"
bad_room crossing 'surfaces cross each other' "$(mbx '0 0 2\n3 0 3\n0 2.5 2\n3 2.5 3\n')"
bad_room source 'feed #1 .* outside the room mesh' "$mb" 's/^feed = z 0.69/feed = z -0.06/'
bad_room receiver 'point #1 .* outside the room mesh' "$mb" 's/^point = z 2.31/point = z 3.06/'
bad_room with-fill 'both "fill" and "mesh"' "$mb, \"fill\": [ { \"geometry\": 1, \"role\": 3 } ]"
bad_room range 'at least one cell' "$mb" 's/^xmesh = -0.125 26 3.125/xmesh = 0 24 3/'
bad_room index 'refers to vertex 99' "$(echo "$mb" | sed 's/\[0, 2, 1/[0, 99, 1/')"
bad_room role 'needs "role"' "$(echo "$mb" | sed 's/"role": 3/"role": 7/')"
bad_room type 'bad value' '"mesh": 5'
bad_room too-many 'the limit is 200000' "$(awk 'BEGIN { printf "\"mesh\": { \"vertices\": [0, 0, 0, 1, 0, 0, 0, 1, 0], \"parts\": [ { \"role\": 2, \"triangles\": [0, 1, 2";
	for (i = 0; i < 200000; i++) printf ", 0, 1, 2"; printf "] } ] }" }')"

echo "--- (F) ga determinism (bit-identical reruns and thread invariance)"
# 乱数生成器を使わない (レイ方向は球面フィボナッチ格子、拡散反射の抽選は
# 決定的な整数ハッシュ、後期残響の符号列は固定初期値の LFSR)。
# OpenMP を使うのは回折の積分だけで、足し込みの順序は固定してある (回折の
# スレッド数不変性は (O) で判定)。
d="$WORK/ga_lossless"
cp "$d/rir.wav" "$d/rir_run1.wav"
if "$GA_SOLVER" "$d" > /dev/null 2>&1 && cmp -s "$d/rir_run1.wav" "$d/rir.wav"; then
	printf "%-26s -> OK (2 回実行がビット一致)\n" "ga rerun determinism"
else
	say_ng "ga rerun determinism"
fi
OMP_NUM_THREADS=1 "$GA_SOLVER" "$d" > /dev/null 2>&1
cp "$d/rir.wav" "$d/rir_n1.wav"
OMP_NUM_THREADS=4 "$GA_SOLVER" "$d" > /dev/null 2>&1
if cmp -s "$d/rir_n1.wav" "$d/rir.wav"; then
	printf "%-26s -> OK (1 と 4 スレッドがビット一致)\n" "ga thread invariance"
else
	say_ng "ga thread invariance"
fi

echo "--- (G) ga error paths (honest non-zero exit, no fabricated output)"
rm -rf "$WORK/ga_empty"; mkdir -p "$WORK/ga_empty"
if "$GA_SOLVER" "$WORK/ga_empty" > /dev/null 2> "$WORK/ga_empty/stderr.log"; then
	say_ng "ga no-input exit" " (should fail)"
elif [ -s "$WORK/ga_empty/stderr.log" ] && [ ! -f "$WORK/ga_empty/rir.wav" ]; then
	printf "%-26s -> OK (non-zero, stderr reason, no rir.wav)\n" "ga no-input exit"
else
	say_ng "ga no-input exit" " (missing stderr reason or fabricated rir)"
fi
# .ofdx の値域外 (image_order = 9) は黙って既定値に落とさず非零終了する
rm -rf "$WORK/ga_badorder"; mkdir -p "$WORK/ga_badorder"
cp "$SRC/ga_floor.ofd" "$WORK/ga_badorder/"
sed 's/"image_order": 2/"image_order": 9/' "$SRC/ga_floor.ofdx" \
	> "$WORK/ga_badorder/ga_floor.ofdx"
if "$GA_SOLVER" "$WORK/ga_badorder" > /dev/null 2> "$WORK/ga_badorder/stderr.log"; then
	say_ng "ga bad image_order exit" " (should fail)"
elif grep -qi "image_order" "$WORK/ga_badorder/stderr.log" && \
     [ ! -f "$WORK/ga_badorder/rir.wav" ]; then
	printf "%-26s -> OK (refused with the offending key)\n" "ga bad image_order exit"
else
	say_ng "ga bad image_order exit" " (no reason in stderr)"
fi
# 音源が室外 (数値を捏造せず失敗する)
rm -rf "$WORK/ga_outside"; mkdir -p "$WORK/ga_outside"
sed 's/^feed = z 3.0 5.0 5.0/feed = z 30.0 5.0 5.0/' "$SRC/ga_floor.ofd" \
	> "$WORK/ga_outside/ga_floor.ofd"
if "$GA_SOLVER" "$WORK/ga_outside" > /dev/null 2> "$WORK/ga_outside/stderr.log"; then
	say_ng "ga source-outside exit" " (should fail)"
elif grep -qi "outside the room" "$WORK/ga_outside/stderr.log"; then
	printf "%-26s -> OK (refused with the reason)\n" "ga source-outside exit"
else
	say_ng "ga source-outside exit" " (no reason in stderr)"
fi
if "$GA_SOLVER" > /dev/null 2>&1; then
	say_ng "ga usage exit" " (should fail)"
else
	say_ok "ga usage exit"
fi

if [ "$status" -ne 0 ]; then
	echo "*** acoustic validation FAILED" >&2
else
	echo "acoustic validation passed"
fi
exit $status
