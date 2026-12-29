/* jsonout.c — metadata.json / metrics.json の書き出し (ADR-0007 契約)
 *
 * metadata.json (必須) : contract_version、ソルバー名/バージョン、格子
 * (Δx・セル数)、fs、音源/受音点座標、音速、実行条件。
 * 互換規則は「追加キーのみ・未知キー無視」 — キーの改名・削除・型変更は禁止。
 *
 * metrics.json (任意) : GUI は自前計算 (RirAnalyzer) を正とするため、
 * v1 では突合用の情報のみ (指標の数値は出さない — 校正なしの絶対値や
 * 動的レンジ不足の T30 を「それらしく」出さない方針と同根)。
 */
#include <stdio.h>
#include <string.h>
#include "acoustic.h"

/* JSON 文字列エスケープ (必要最小限 : \ " と制御文字) */
static void jput_str(FILE *fp, const char *s)
{
	fputc('"', fp);
	for (; *s; s++) {
		unsigned char c = (unsigned char)*s;
		if (c == '"' || c == '\\') {
			fputc('\\', fp);
			fputc(c, fp);
		}
		else if (c < 0x20) {
			fprintf(fp, "\\u%04x", c);
		}
		else {
			fputc(c, fp);
		}
	}
	fputc('"', fp);
}

/* 周波数依存インピーダンスのフィット 1 個を JSON オブジェクトで出す */
static void fd_json(FILE *fp, const ac_fdfit_t *fd)
{
	fprintf(fp, "{ \"model\": \"%s\", \"status\": \"%s\", \"r\": %.10g, "
	        "\"m_s\": %.10g, \"k_per_s\": %.10g }",
	        (fd->model == 1) ? "mass" : (fd->model == 2) ? "stiffness" : "none",
	        (fd->status == 1) ? "fitted" : (fd->status == 2) ? "unrealizable" :
	        (fd->status == 3) ? "angle_dependent" : "off",
	        fd->r, fd->m, fd->k);
}

int ac_write_metadata(ac_t *ac)
{
	char path[AC_PATH_MAX + 16];
	FILE *fp;
	int r;

	if (snprintf(path, sizeof(path), "%s/metadata.json", ac->workdir)
	    >= (int)sizeof(path))
		return 1;
	fp = ac_fopen(path, "w");
	if (!fp) {
		ac_err(ac, "cannot write metadata.json in %s", ac->workdir);
		return 1;
	}
	fprintf(fp, "{\n");
	fprintf(fp, "  \"contract_version\": %d,\n", AC_CONTRACT_VERSION);
	fprintf(fp, "  \"solver\": \"%s\",\n", AC_SOLVER_NAME);
	fprintf(fp, "  \"solver_version\": \"%s\",\n", AC_SOLVER_VERSION);
	fprintf(fp, "  \"input_file\": ");
	jput_str(fp, ac->ofd_name);
	fprintf(fp, ",\n");
	fprintf(fp, "  \"grid\": {\n");
	fprintf(fp, "    \"dx_m\": %.10g,\n", ac->dx);
	fprintf(fp, "    \"cells\": [%d, %d, %d],\n", ac->nx, ac->ny, ac->nz);
	fprintf(fp, "    \"origin_m\": [%.10g, %.10g, %.10g],\n",
	        ac->x0, ac->y0, ac->z0);
	fprintf(fp, "    \"size_m\": [%.10g, %.10g, %.10g]\n",
	        ac->nx * ac->dx, ac->ny * ac->dx, ac->nz * ac->dx);
	fprintf(fp, "  },\n");
	fprintf(fp, "  \"sample_rate\": %d,\n", ac->fs);
	fprintf(fp, "  \"duration_s\": %.10g,\n", ac->duration);
	fprintf(fp, "  \"steps\": %d,\n", ac->nsteps);
	fprintf(fp, "  \"speed_of_sound_mps\": %.10g,\n", AC_C0);
	fprintf(fp, "  \"density_kgm3\": %.10g,\n", AC_RHO0);
	fprintf(fp, "  \"source\": {\n");
	fprintf(fp, "    \"pos_m\": [%.10g, %.10g, %.10g],\n",
	        ac->x0 + (ac->isrc + 0.5) * ac->dx,
	        ac->y0 + (ac->jsrc + 0.5) * ac->dx,
	        ac->z0 + (ac->ksrc + 0.5) * ac->dx);
	fprintf(fp, "    \"type\": \"gaussian_derivative_soft\",\n");
	fprintf(fp, "    \"fmax_hz\": %.10g,\n", ac->fmax);
	fprintf(fp, "    \"sigma_s\": %.10g,\n", ac->sigma);
	fprintf(fp, "    \"t0_s\": %.10g,\n", ac->t0);
	/* rir.wav の最初の標本の時刻 (追加キー)。この時間軸では、直接音の
	 * 波形が s'(t - r/c) にちょうど一致する (s は t0 だけ遅れたパルス) :
	 *   1 : 標本 n は n+1 回目の更新の後の圧力 (添字が 1 つ進んでいる)
	 *   1/2 : p の差分 p(n+1) - p(n) は中間時刻の湧き出しで進むのに、
	 *         足しているのは s((n+1) dt)
	 * 番人は検証 (s) の到達時刻の判定。 */
	fprintf(fp, "    \"first_sample_time_s\": %.10g\n", 1.5 * ac->dt);
	fprintf(fp, "  },\n");
	/* 複数音源の契約 (ADR-0010) : source は feed #1 のまま (互換)、使用した
	 * 全音源はスナップ後のセル中心で sources に列挙する。
	 * gain / delay_s (Decision 7) はキー追加のみ (既定 1 / 0)。 */
	fprintf(fp, "  \"multi_source\": %s,\n", ac->multi_source ? "true" : "false");
	fprintf(fp, "  \"sources\": [\n");
	/* directivity_a / aim (ADR-0014) も追加キー : 実際に使った実効 a
	 * (D = a + (1-a) cos、無指向 = 1) と正規化した向き (無指向は [0, 0, 0]) */
	for (r = 0; r < ac->nsrc; r++) {
		const double a = ac->srca ? ac->srca[r] : 1.0;
		const double *u = (ac->srca && a < 1.0) ? ac->srcaim + 3 * r : NULL;
		fprintf(fp, "    { \"pos_m\": [%.10g, %.10g, %.10g], "
		        "\"gain\": %.10g, \"delay_s\": %.10g, \"directivity_a\": %.10g, "
		        "\"aim\": [%.10g, %.10g, %.10g] }%s\n",
		        ac->x0 + (ac->srccell[3 * r + 0] + 0.5) * ac->dx,
		        ac->y0 + (ac->srccell[3 * r + 1] + 0.5) * ac->dx,
		        ac->z0 + (ac->srccell[3 * r + 2] + 0.5) * ac->dx,
		        ac->srcgain[r], ac->srcdelay[r], a,
		        u ? u[0] : 0.0, u ? u[1] : 0.0, u ? u[2] : 0.0,
		        (r + 1 < ac->nsrc) ? "," : "");
	}
	fprintf(fp, "  ],\n");
	fprintf(fp, "  \"receivers\": [\n");
	for (r = 0; r < ac->nrecv; r++) {
		const ac_recv_t *rv = &ac->recv[r];
		fprintf(fp, "    { \"name\": ");
		jput_str(fp, rv->name);
		fprintf(fp, ", \"pos_m\": [%.10g, %.10g, %.10g], \"file\": ",
		        ac->x0 + (rv->ic + 0.5) * ac->dx,
		        ac->y0 + (rv->jc + 0.5) * ac->dx,
		        ac->z0 + (rv->kc + 0.5) * ac->dx);
		jput_str(fp, rv->file);
		fprintf(fp, " }%s\n", (r + 1 < ac->nrecv) ? "," : "");
	}
	fprintf(fp, "  ],\n");
	fprintf(fp, "  \"boundary_alpha\": [%.10g, %.10g, %.10g, %.10g, %.10g, %.10g],\n",
	        ac->alpha[AC_XM], ac->alpha[AC_XP], ac->alpha[AC_YM],
	        ac->alpha[AC_YP], ac->alpha[AC_ZM], ac->alpha[AC_ZP]);
	/* 実効 alpha の出所 (追加キーのみ — ADR-0007 の既存キーは不変)。
	 * boundary_alpha は「有効帯域と重なるバンドの平均」なので、その根拠を
	 * バンド別の生値と使ったバンド数・上端で示す。 */
	{
		int w, b;
		fprintf(fp, "  \"boundary_alpha_bands\": [\n");
		for (w = 0; w < AC_NWALL; w++) {
			fprintf(fp, "    [");
			for (b = 0; b < AC_NBAND_OFDX; b++)
				fprintf(fp, "%.10g%s", ac->alpha_bands[w][b],
				        (b + 1 < AC_NBAND_OFDX) ? ", " : "");
			fprintf(fp, "]%s\n", (w + 1 < AC_NWALL) ? "," : "");
		}
		fprintf(fp, "  ],\n");
		fprintf(fp, "  \"boundary_alpha_band_f0_hz\": %.10g,\n", AC_BAND_F0);
		fprintf(fp, "  \"boundary_alpha_bands_used\": %d,\n", ac->alpha_nband);
		fprintf(fp, "  \"boundary_alpha_band_hi_hz\": %.10g,\n", ac->alpha_band_hi);
	}
	if (ac->nfill > 0) {       /* 直方体でない室 (追加キー)。格子の上の実効値 */
		int n, first = 1;
		fprintf(fp, "  \"room\": { \"volume_m3\": %.10g, \"surface_m2\": %.10g },\n",
		        ac->room_vol, ac->room_area);
		fprintf(fp, "  \"room_fill\": [");
		for (n = 0; n < ac->ngeom; n++)
			if (ac->fill_role[n]) {
				fprintf(fp, "%s{ \"geometry\": %d, \"role\": %d }",
				        first ? "" : ", ", n + 1, (int)ac->fill_role[n]);
				first = 0;
			}
		fprintf(fp, "],\n");
	}
	if (ac->mesh) {            /* 三角形メッシュの室 (追加キー)。容積・表面積は厳密 */
		const ac_mesh_t *m = ac->mesh;
		int n;
		fprintf(fp, "  \"room\": { \"volume_m3\": %.10g, \"surface_m2\": %.10g },\n",
		        m->vol, m->stot);
		fprintf(fp, "  \"room_mesh\": { \"triangles\": %d, \"volume_m3\": %.10g, "
		        "\"surface_m2\": %.10g, \"grid_volume_m3\": %.10g, "
		        "\"thin_wall_faces\": %ld, \"parts\": [\n", m->nt, m->vol, m->stot,
		        m->gvol, m->nthin);
		for (n = 0; n < m->np; n++) {
			const ac_mpart_t *q = &m->pt[n];
			fprintf(fp, "    { \"name\": ");
			jput_str(fp, q->name);
			fprintf(fp, ", \"role\": %d, \"smooth\": %s, \"triangles\": %d, "
			        "\"area_m2\": %.10g, \"boundary_alpha\": %.10g, "
			        "\"boundary_zeta\": %.10g, \"impedance_faces\": %ld", q->role,
			        q->smooth ? "true" : "false", q->nt, q->area, q->alpha, q->zeta, q->nface);
			if (ac->fd_imp) {
				fprintf(fp, ", \"fd_impedance\": ");
				fd_json(fp, &q->fd);
			}
			fprintf(fp, " }%s\n", (n + 1 < m->np) ? "," : "");
		}
		fprintf(fp, "  ] },\n");
	}
	/* 角度依存吸音 (opt-in) — 追加キーのみ。boundary_zeta は境界に実際に
	 * 使った規格化インピーダンス (剛壁は 0)。off でも従来式の
	 * Z/(rho c) が入るので、両モードの壁を同じ土俵で比べられる。 */
	fprintf(fp, "  \"angle_dependent_absorption\": %s,\n",
	        ac->angle_dep ? "true" : "false");
	fprintf(fp, "  \"boundary_zeta\": [%.10g, %.10g, %.10g, %.10g, %.10g, %.10g],\n",
	        ac->wzeta[AC_XM], ac->wzeta[AC_XP], ac->wzeta[AC_YM],
	        ac->wzeta[AC_YP], ac->wzeta[AC_ZM], ac->wzeta[AC_ZP]);
	/* 帯域内の周波数依存インピーダンス (opt-in) — 追加キーのみ。壁ごとの
	 * フィット結果 zeta(w) = r + i w m (mass) / r + k/(i w) (stiffness)。
	 * model "none" は周波数非依存 (boundary_zeta がそのまま境界)、status は
	 * off / fitted / unrealizable (warning、平均に戻した) / angle_dependent。 */
	fprintf(fp, "  \"frequency_dependent_impedance\": %s,\n",
	        ac->fd_imp ? "true" : "false");
	{
		int w;
		fprintf(fp, "  \"boundary_fd_impedance\": [\n");
		for (w = 0; w < AC_NWALL; w++) {
			fprintf(fp, "    ");
			fd_json(fp, &ac->wfd[w]);
			fprintf(fp, "%s\n", (w + 1 < AC_NWALL) ? "," : "");
		}
		fprintf(fp, "  ],\n");
	}
	fprintf(fp, "  \"t_sabine_s\": %.10g,\n", ac->tsab);   /* -1 = A=0 (無限大) */
	fprintf(fp, "  \"rigid_geometries\": %d,\n", ac->ngeom);
	/* 形状ごとのボクセル化結果 (追加キーのみ)。1 形状 = 1 行で、extent_m は
	 * .ofd の直方体と同じ並び [x1, x2, y1, y2, z1, z2] (セル面) — 実際に
	 * 剛体になった領域を GUI/利用者が確かめられるように出す。 */
	{
		int n;
		fprintf(fp, "  \"geometry_voxels\": [\n");
		for (n = 0; n < ac->ngeom; n++) {
			const ac_gvox_t *gv = &ac->gvox[n];
			double dv = ac->dx * ac->dx * ac->dx;
			/* boundary_* は表面の境界 (.ofdx acoustic.obstacles[]。指定なし =
			 * 剛体 = alpha 0 / zeta 0 / 界面 0)。 */
			fprintf(fp, "    { \"shape\": %d, \"cells\": %ld, \"volume_m3\": %.10g, "
			        "\"centroid_m\": [%.10g, %.10g, %.10g], "
			        "\"extent_m\": [%.10g, %.10g, %.10g, %.10g, %.10g, %.10g], "
			        "\"boundary_alpha\": %.10g, \"boundary_zeta\": %.10g, "
			        "\"impedance_faces\": %ld",
			        ac->geom[n].shape, gv->ncell, gv->ncell * dv,
			        gv->cen[0], gv->cen[1], gv->cen[2],
			        gv->lo[0], gv->hi[0], gv->lo[1], gv->hi[1], gv->lo[2], gv->hi[2],
			        gv->alpha, gv->zeta, gv->nface);
			if (ac->fd_imp) {          /* 周波数依存のフィット (追加キー) */
				fprintf(fp, ", \"fd_impedance\": ");
				fd_json(fp, &gv->fd);
			}
			fprintf(fp, " }%s\n", (n + 1 < ac->ngeom) ? "," : "");
		}
		fprintf(fp, "  ],\n");
	}
	fprintf(fp, "  \"ofdx_sidecar\": %s\n", ac->have_ofdx ? "true" : "false");
	fprintf(fp, "}\n");
	return (fclose(fp) == 0) ? 0 : 1;
}

int ac_write_metrics(ac_t *ac)
{
	char path[AC_PATH_MAX + 16];
	FILE *fp;

	if (snprintf(path, sizeof(path), "%s/metrics.json", ac->workdir)
	    >= (int)sizeof(path))
		return 1;
	fp = ac_fopen(path, "w");
	if (!fp) {
		ac_err(ac, "cannot write metrics.json in %s", ac->workdir);
		return 1;
	}
	fprintf(fp, "{\n");
	fprintf(fp, "  \"note\": \"acoustic metrics are computed by the GUI "
	            "(RirAnalyzer); this file is informational\",\n");
	fprintf(fp, "  \"solver\": \"%s %s\",\n", AC_SOLVER_NAME, AC_SOLVER_VERSION);
	if (ac->tsab > 0.0)
		fprintf(fp, "  \"t_sabine_s\": %.10g\n", ac->tsab);
	else
		fprintf(fp, "  \"t_sabine_s\": -1\n");
	fprintf(fp, "}\n");
	return (fclose(fp) == 0) ? 0 : 1;
}
