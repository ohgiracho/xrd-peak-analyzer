"""Korean / English UI strings for the Streamlit web app.

Core modules (``analysis``, ``battery_metrics``, ``view_model``) keep their English dict keys
and values untouched; everything here is applied only right before display.
"""
from __future__ import annotations

import re
from typing import Any, Iterable

DEFAULT_LANG = "ko"
LANGS = ("ko", "en")
LANG_LABELS = {"ko": "한국어", "en": "English"}


TRANSLATIONS: dict[str, dict[str, str]] = {
    "ko": {
        # ---- masthead / page ----
        "page_title": "XRD Peak Analyzer — 배터리 소재 상 스크리닝",
        "app_title": "XRD Peak Analyzer",
        "app_subtitle": "배터리 소재 XRD 1차 상 스크리닝 · 구조 진단",
        "lang_label": "언어",
        "scope_note": "1차 스크리닝 전용 · Rietveld 정밀화 미포함 · 오픈소스 DB 기준",
        "library_line": "라이브러리 {library}",
        "library_line_count": "라이브러리 {library} · 필터 후 {count}개 상 검색",
        "context_line": "화학계 {chem} · 프리셋 {preset}",
        "sample_line": "시료 <b>{label}</b> · {kind} · λ = {wl} Å · 매칭에 사용한 피크 {n}개",
        "kind_profile": "연속 프로파일",
        "kind_peak_list": "피크 리스트",
        # ---- compact segmented-control labels & quiet chrome ----
        "seg_mode_single": "단일 시료",
        "seg_mode_compare": "다중 비교",
        "seg_src_demo": "데모",
        "seg_src_upload": "업로드",
        "seg_scale_linear": "선형",
        "seg_scale_sqrt": "√I",
        "seg_scale_log": "로그",
        "seg_curve_bg": "배경 차감",
        "seg_curve_raw": "원본",
        "seg_scope_curated": "선별 DB · 148상",
        "seg_scope_full": "전체 DB · 21.6k상",
        "y_scale_short": "세로축",
        "curve_short": "곡선",
        "cmp_demo_caption": "NCM622 초기 vs 사이클 후 패턴을 바로 비교합니다.",
        "sb_settings": "분석 설정",
        "jade_toggle": "로컬 Jade 카드 DB 포함",
        "jade_help": "data/ 폴더의 로컬 Jade 내보내기 카드(reference_library.jade_local_exports.json)를 후보 검색에 포함합니다.",
        "meta_sample": "시료",
        "meta_wl": "λ",
        "meta_peaks": "매칭 피크",
        "meta_library": "라이브러리",
        "meta_phases": "{count}개 상",
        "meta_chem": "화학계",
        "meta_preset": "프리셋",
        "meta_count": "{n}개",
        "ro_ratio_label": "I(003)/I(104)",
        "ro_size_label": "평균 결정립 D",
        "quality_line1": "Score {score}",
        "quality_line2": "일치 {cov} · 설명 {sup}",
        # ---- sidebar ----
        "sb_mode": "분석 모드",
        "mode_single": "단일 시료 스크리닝",
        "mode_compare": "다중 패턴 비교",
        "sb_input": "입력 데이터",
        "src_demo": "내장 배터리 데모",
        "src_upload": "XRD 파일 업로드 (.txt·.xy·.csv·.dat·Jade)",
        "demo_select": "데모 패턴",
        "upload_single": "XRD 패턴 또는 피크 리스트 (.txt·.xy·.csv·.dat·Jade)",
        "cmp_demo": "1클릭 데모: NCM622 초기 vs 사이클 후",
        "cmp_upload": "XRD 파일 2–4개 업로드",
        "upload_multi": "XRD 패턴 2–4개 (첫 파일이 기준 시료)",
        "upload_too_many": "앞의 4개 파일만 비교합니다.",
        "sb_scope": "참조 라이브러리 범위",
        "scope_curated": "배터리·황화물·셀렌화물·산화물 선별 DB (148개 상 · 즉시)",
        "scope_full": "전체 오픈 광물 DB (약 21.6k개 상)",
        "scope_curated_short": "선별 DB",
        "scope_full_short": "전체 오픈 광물 DB",
        "scope_unified_short": "통합 DB",
        "scope_full_note": "전체 DB는 첫 실행 때 약 120 MB의 JSON을 읽습니다. 화학계·원소 필터와 함께 사용하면 무관한 규산염 광물을 차단할 수 있습니다.",
        "scope_unified_note": "Materials Project · COD 무기물 + 배터리 선별 + AMCSD·RRUFF 통합 DB(약 5.7만 상)를 사용합니다. 주기율표 원소 필터를 함께 쓰면 정확도와 속도가 높아집니다.",
        "sb_chem": "화학계 · 원소 필터",
        "chem_preset": "화학계 프리셋",
        "chem_all": "전체 원소",
        "chem_ncm": "Li-NCM / LCO (Li, Ni, Co, Mn, O)",
        "chem_na": "Na 양극 (Na, Cr, O)",
        "chem_lis": "Li-S 계 (Li, S, V, Fe, C, N)",
        "chem_sulfide": "황화물·촉매 (Mo, Ni, Ru, Co, Fe, Cu, S 등)",
        "chem_selenide": "셀렌화물 (Mo, Ni, Ru, Co, Fe, Cu, Se 등)",
        "chem_oxide": "산화물·수산화물 (Ni, Co, Mn, Fe, Mo, V, O, H 등)",
        "chem_sse": "전고체 전해질 SSE (LLZO·LPSCl·LATP·할라이드)",
        "chem_sib": "소듐이온 양극 SIB (P2/O3·NVP·NFPP·PBA)",
        "chem_si": "Si / 흑연 음극 (Si, C)",
        "chem_lfp": "LFP (Li, Fe, P, O)",
        "chem_custom": "직접 지정",
        "fine_tune": "원소 세부 조정",
        "req_el": "반드시 포함할 원소",
        "allow_el": "허용 원소만",
        "allow_help": "화학식의 모든 원소가 이 목록(또는 필수 원소)에 있을 때만 후보로 남깁니다.",
        "excl_el": "제외할 원소",
        "sb_screening": "스크리닝 프리셋 · 파라미터",
        "screening_preset": "스크리닝 프리셋",
        "scr_balanced": "균형 (기본값)",
        "scr_strict": "엄격 (노이즈가 많은 실험 데이터)",
        "scr_broad_shift": "저결정성·시프트 (±0.40°)",
        "scr_sensitive": "고감도 (약한 불순물 탐색)",
        "wavelength": "X선 파장",
        "wl_custom": "직접 입력",
        "custom_wl": "사용자 지정 파장 (Å)",
        "wl_note": "기준 2θ 위치(Cu Kα 1.5406 Å 기준)는 Bragg 법칙에 따라 선택한 파장으로 자동 환산됩니다.",
        "bg_toggle": "배경(Background) 차감",
        "exotic_toggle": "고압·비상온 상 제외",
        "advanced": "고급 파라미터",
        "p_tol": "허용 오차 (° 2θ)",
        "p_min_rel": "최소 상대 강도 (%)",
        "p_min_prom": "최소 돌출도 Prominence (%)",
        "p_min_sep": "최소 피크 간격 (° 2θ)",
        "p_max_peaks": "최대 피크 수",
        "p_top": "표시할 후보 상 수",
        "p_scherrer_k": "Scherrer 상수 K",
        "p_instr_fwhm": "장비 FWHM (°)",
        "p_input_kind": "입력 형식",
        "kind_auto": "자동 감지",
        "sb_footer": "오프라인 실행 · 오픈 참조 데이터 · 데이터가 이 세션 밖으로 나가지 않습니다.",
        "focus_sample": "집중 분석 시료 (요약·차트·탭)",
        # ---- readout strip ----
        "ro_primary": "1순위 후보 상",
        "ro_quality": "매칭 신뢰 수준",
        "ro_peaks": "피크 설명률",
        "ro_battery": "배터리 구조 지표",
        "no_match": "신뢰할 만한 후보 없음",
        "no_match_sub": "원소 필터를 완화하거나 입력 파일을 확인하세요",
        "quality_sub": "Score {score} · 기준 피크 일치율 {cov} · 측정 강도 설명률 {sup}",
        "peaks_sub": "미설명 {u}개 · 전체 검출 {d}개",
        "bat_no_lattice": "층상 (003)/(104) 반사 확인 · 격자 피팅 불가",
        "bat_mean_size": "{n}개 피크의 평균 Scherrer 결정립 크기",
        "bat_impurity": "불순물 후보 {n}개",
        "bat_none": "층상 산화물 신호·FWHM 정보 없음",
        # ---- diffraction section ----
        "diff_title": "회절 패턴 · 기준 스틱 오버레이",
        "overlay": "겹쳐 볼 기준 상 (최대 5개)",
        "y_scale": "세로축 스케일",
        "scale_linear": "선형",
        "scale_sqrt": "제곱근",
        "scale_log": "로그",
        "curve_mode": "곡선 표시",
        "curve_bg": "배경 차감",
        "curve_raw": "원본",
        "baseline": "배경선",
        "baseline_help": "원본 곡선 모드에서 추정 배경선(baseline)을 함께 표시합니다.",
        "cap_peaklist": "피크 리스트 입력: 관측 피크를 스틱으로 표시합니다. 배경·FWHM 분석은 제공되지 않습니다.",
        "cap_bg_off": "배경 차감이 꺼져 있거나 프로파일이 너무 짧아 원본 곡선을 표시합니다.",
        # ---- phase tab ----
        "h_ranked": "후보 상 순위",
        "h_score_cmp": "후보별 점수 비교",
        "no_candidate": "신뢰 기준을 통과한 후보가 없습니다. 원소 필터를 완화하거나 '고감도' 프리셋을 사용해 보세요.",
        "h_matched": "주상 매칭 반사 — {name}",
        "m_obs_2t": "관측 2θ (°)",
        "m_ref_2t": "기준 2θ (°)",
        "m_d_obs": "관측 d (Å)",
        "m_i_obs": "관측 I (%)",
        "m_i_ref": "기준 I (%)",
        "m_conf": "신뢰도",
        "m_note": "비고",
        "h_impurity": "불순물 후보 상",
        "impurity_none": "주상과 겹치지 않는 고유 피크를 가진 이차상이 없습니다.",
        "h_unexplained": "미설명 피크",
        "unexplained_none": "매칭 피크가 모두 주상 또는 불순물 후보로 설명됩니다.",
        "h_warnings": "경고 및 해석 시 유의사항",
        "disclaimer": (
            "1차 탐색·매칭(search-match) 스크리닝 결과입니다. 최종 상 동정은 CIF 기반 Rietveld 정밀화와 "
            "도메인 지식으로 확인하세요. Kα2 제거와 정량 상분율 계산은 포함되지 않습니다."
        ),
        # ---- peaks tab ----
        "h_peak_table": "피크 표",
        "peaks_used": "검출된 {d}개 피크 중 {m}개를 매칭에 사용했습니다.",
        "full_text": "전체 텍스트 리포트 미리보기 (영문)",
        # ---- battery tab ----
        "h_layered": "층상 산화물 구조 진단",
        "split_006": "(006)/(102) 분리폭",
        "split_108": "(108)/(110) 분리폭",
        "help_ratio": "1.2 이상이면 Li⁺/Ni²⁺ 양이온 혼합이 적은 양호한 층상 구조로 봅니다.",
        "help_split": "두 반사가 뚜렷이 갈라질수록 육방정 층상 질서가 잘 발달한 상태입니다.",
        "help_ca": "4.90보다 크면(이상적 입방 최밀충전 4.899) α-NaFeO₂형 층상 격자와 일치합니다.",
        "bullet_peaks": "(003) 위치 {p003} · (104) 위치 {p104} (2θ)",
        "bullet_doublet": (
            "(006)/(102)와 (108)/(110) 이중선이 뚜렷이 분리되면 육방정 층상 질서가 잘 발달한 상태이고, "
            "합쳐져 보이면 입방정 유사 무질서나 심한 피크 퍼짐을 의심할 수 있습니다."
        ),
        "bullet_ca": "c/a가 약 4.90(이상적 입방 최밀충전 4.899)보다 크면 α-NaFeO₂형 층상 격자와 일치합니다.",
        "bullet_lattice": "격자 피팅에는 지수화된 반사 {n}개를 사용했습니다 (1/d² 최소제곱, 육방정 설정).",
        "no_layered": (
            "1순위 후보에서 층상 산화물(R-3m) 신호가 확인되지 않아 I(003)/I(104), 이중선 분리폭, "
            "육방정 격자상수는 표시하지 않습니다."
        ),
        # ---- LMR honeycomb superlattice ----
        "ro_superlattice_on": "초격자 {pos}° · {pct}%",
        "ro_superlattice_on_nopct": "초격자 {pos}° 검출",
        "h_superlattice": "LMR 허니콤 초격자 (20–25°)",
        "superlattice_metric_label": "초격자 I(20–25°)/I(003)",
        "superlattice_help": (
            "Cu Kα 환산 20–25° (d ≈ 4.4–3.6 Å) 구간의 약한 반사는 Li-rich 층상 산화물(LMR/OLO)에서 "
            "전이금속층 안의 Li⁺와 Mn⁴⁺이 LiMn₆ 허니콤으로 정렬된 C2/m (Li₂MnO₃형) 초격자에서 나옵니다. "
            "적층 결함이 많으면 넓어지고 약해지므로, 강도는 정렬 정도의 상대 지표로만 사용하세요."
        ),
        "superlattice_detected_note": (
            "{pos}° (d = {d} Å)에서 C2/m 허니콤 초격자 반사가 확인됐습니다 · I/I(003) = {pct}% · "
            "SNR {snr} · 검출 경로: {src}."
        ),
        "superlattice_not_detected_note": (
            "LMR 후보이지만 20–25° 허니콤 초격자 반사가 뚜렷하게 분리되지 않았습니다. 적층 결함으로 넓어져 "
            "노이즈에 묻혔거나 Li₂MnO₃형 정렬이 약할 수 있습니다."
        ),
        "superlattice_src_detected_peak": "피크 검출 목록",
        "superlattice_src_profile_window": "프로파일 창 탐색 (피크 임계값 미만의 약한 언덕)",
        # ---- olivine LFP / LMFP ----
        "ro_lfp_label": "올리빈 LFP 격자 부피 V",
        "ro_lfp_state_pure_lfp": "단일상 LiFePO₄",
        "ro_lfp_state_two_phase_lfp_fp": "LiFePO₄ + FePO₄ 2상",
        "ro_lfp_state_delithiated_fp": "탈리튬 FePO₄",
        "ro_lfp_state_olivine_lmfp": "올리빈 LMFP",
        "ro_lfp_state_other_olivine": "부상 올리빈",
        "h_lfp": "올리빈 LFP / LMFP 구조 진단 (Pnma)",
        "lfp_ratio_label": "I(020)/I(200)",
        "lfp_volume_label": "단위세포 부피 V",
        "lfp_phase_state_label": "상 상태 (LiFePO₄ / FePO₄)",
        "lfp_help_ratio": (
            "(020)과 (200) 반사의 강도비입니다. 기준 카드 값과 크게 다르면 판상 입자의 b축 우선 배향을 "
            "의심할 수 있습니다 (Li⁺ 확산 채널은 [010] 방향)."
        ),
        "lfp_help_vol": (
            "사방정 Pnma 격자의 V = a·b·c 입니다. LiFePO₄는 약 291 Å³, FePO₄(heterosite)는 약 272 Å³이며, "
            "Mn 치환(LMFP)이 늘면 V가 커집니다."
        ),
        "lfp_lattice_bullet": "격자 피팅에는 지수화된 반사 {n}개를 사용했습니다 (1/d² 최소제곱, 사방정 Pnma). 기준 상: {phase}.",
        "lfp_peaks_note": "(020) 위치 {p020} · (200) 위치 {p200} (2θ)",
        "lfp_pure_ok": "FePO₄ 표지 반사가 보이지 않습니다. 단일상 올리빈 LiFePO₄와 일치합니다.",
        "lfp_two_phase_warn": (
            "LiFePO₄/FePO₄(heterosite) 2상 공존 신호입니다 (반대 상 표지 반사: {peaks}). 부분 충전 또는 "
            "불완전한 리튬화 상태일 수 있습니다."
        ),
        "lfp_delithiated_note": "주상이 탈리튬된 FePO₄(heterosite)입니다. 완전 충전 상태이거나 화학적 탈리튬 시료일 수 있습니다.",
        "lfp_lmfp_note": "Mn이 포함된 올리빈(LMFP)으로 판정했습니다. Mn/Fe 비에 따라 격자 부피가 달라집니다.",
        "lfp_other_olivine_note": "올리빈 상이 주상이 아니라 부상(불순물 후보)으로만 확인됐습니다. 상 상태 판정은 참고용입니다.",
        "lfp_impurity_hints": "합성 불순물 가능성: {hints}",
        "h_scherrer": "Scherrer 결정립 크기 · FWHM (반치폭)",
        "scherrer_caption": (
            "D = Kλ / (β cos θ), K = {k}, λ = {wl} Å, 장비 FWHM {instr}° 보정. 변형(strain)에 의한 "
            "퍼짐은 분리하지 않았으므로 D는 하한 추정값입니다 (분리하려면 Williamson–Hall 분석 사용)."
        ),
        # ---- compare tab ----
        "compare_switch": (
            "사이드바에서 **다중 패턴 비교** 모드로 바꾸면 2–4개 패턴을 겹쳐 보고 시료 간 피크 이동(Δ2θ, Δd)과 "
            "배터리 지표를 정량 비교할 수 있습니다."
        ),
        "compare_demo_btn": "1클릭 데모 실행: NCM622 초기 vs 사이클 후",
        "compare_need_two": "파일을 2개 이상 올려 주세요. 첫 번째 파일이 기준 시료가 됩니다.",
        "cmp_offset": "세로 오프셋 (%)",
        "cmp_normalize": "정규화",
        "cmp_guides": "점선 가이드는 기준 시료 **{label}**의 강한 피크 위치입니다.",
        "h_shift": "피크 이동 표 (기준 시료 대비)",
        "only_shifted": "이동한 피크만 보기",
        "dl_shift": "피크 이동 표 다운로드 (CSV)",
        "no_ref_peaks": "이동 비교에 쓸 기준 피크가 없습니다.",
        "h_metric_cmp": "시료별 지표 비교",
        "metric_caption": (
            "사이클 후 I(003)/I(104) 감소, c 증가, FWHM 증가는 각각 Li⁺/Ni²⁺ 양이온 혼합 증가, 격자 팽창, "
            "미세 변형·입자 균열의 전형적 신호입니다. 최종 판단은 Rietveld 정밀화로 확인하세요."
        ),
        # ---- tabs ----
        "tab_phase": "상 동정",
        "tab_peaks": "피크 · Scherrer",
        "tab_battery": "배터리 진단",
        "tab_compare": "다중 패턴 비교",
        "tab_focus_phase": "집중 시료: 상 · 피크",
        "tab_focus_battery": "집중 시료: 배터리",
        # ---- downloads / footer ----
        "dl_title": "결과 다운로드",
        "dl_csv": "피크 CSV",
        "dl_html": "HTML 리포트",
        "dl_txt": "TXT 리포트",
        "dl_json": "JSON 리포트",
        "footnote": (
            "XRD Peak Analyzer · 오픈 참조 데이터 기반 1차 탐색·매칭 스크리닝. 결과는 전문가 검토를 위한 "
            "후보이며 확정된 상 동정이 아닙니다."
        ),
        # ---- empty / error states ----
        "empty_compare": "사이드바에서 XRD 파일 2–4개를 올리거나 1클릭 NCM622 초기 vs 사이클 후 데모를 선택하세요.",
        "empty_single": "XRD 패턴(.txt·.xy·.csv·.dat·Jade 내보내기)을 올리거나 내장 배터리 데모를 선택하세요.",
        "spin_full": "전체 오픈 광물 DB를 불러오는 중입니다 (첫 실행은 1분 정도 걸릴 수 있습니다)…",
        "spin_curated": "참조 라이브러리와 대조하는 중…",
        "spin_unified": "통합 DB에서 결정상을 매칭하는 중… (최초 1회 로딩 약 10초)",
        "err_value": "**{label}** 분석 실패: {exc}",
        "err_unexpected": "**{label}** 처리 중 예기치 못한 오류: {exc}",
        # ---- chart strings ----
        "ch_intensity_linear": "강도 (%, 선형)",
        "ch_intensity_sqrt": "√강도 (제곱근)",
        "ch_intensity_log": "log₁₀ 강도 (%)",
        "ch_measured_bg": "측정 (배경 차감)",
        "ch_measured_raw": "측정 (원본)",
        "ch_measured": "측정",
        "ch_baseline": "추정 배경선",
        "ch_peaklist": "관측 피크 리스트",
        "ch_peaks_suffix": "{role} 피크",
        "ch_role": "역할",
        "ch_iref": "기준 I (%)",
        "ch_select_ref": "겹쳐 볼 기준 상을 선택하면 스틱 패턴이 표시됩니다",
        "ch_no_candidate": "신뢰 기준을 통과한 후보 상이 없습니다.",
        "ch_value01": "값 (0–1)",
        "ch_formula": "화학식",
        "ch_matched_peaks": "일치 피크",
        "ch_no_fwhm": "FWHM·Scherrer 분석은 연속 프로파일 입력에서만 가능합니다 (피크 리스트 불가).",
        "ch_net_fwhm": "보정 FWHM",
        "ch_size_axis": "결정립 크기 D (nm)",
        "ch_scherrer_d": "Scherrer D (nm)",
        "ch_mean_d": "평균 D = {d:.1f} nm",
        "ch_no_patterns": "비교할 패턴이 없습니다.",
        "ch_norm_axis": "정규화 강도 (%) + 오프셋",
        "ch_net_axis": "순 강도 (counts) + 오프셋",
        "ch_score": "Score(종합 점수)",
        "ch_coverage": "Coverage(기준 피크 일치율)",
        "ch_support": "Obs. Support(측정 강도 설명률)",
        "ch_excluded_peaks": "제외된 피크 (마스킹)",
        "ch_excluded_status": "상태: 상 매칭에서 제외됨",
        "ch_orig_intensity": "원 강도",
        # ---- peak exclusion / masking ----
        "mask_title": "피크 제외 · 기판/카본 마스킹",
        "mask_title_n": "피크 제외 · 기판/카본 마스킹 ({n}개 위치 제외 중)",
        "mask_caption": (
            "이미 알고 있는 기판·카본 피크를 상 매칭 전에 뺍니다. 남은 피크 중 가장 강한 피크를 "
            "100%로 다시 정규화하며, 제외 위치 ±{tol}° 안의 피크가 빠집니다."
        ),
        "mask_presets": "빠른 기판·카본 프리셋",
        "mask_preset_carbon": "카본·흑연 (002) ~26.5°",
        "mask_preset_al": "Al 호일 (111)/(200) ~38.5°, 44.7°",
        "mask_preset_cu": "Cu 호일 (111)/(200) ~43.3°, 50.4°",
        "mask_detected": "매칭에 쓰인 피크 — 클릭해 제외",
        "mask_detected_cap": "강도 상위 {n}개 피크만 표시합니다.",
        "mask_custom": "직접 입력 2θ (°)",
        "mask_add": "추가",
        "mask_excluded": "제외 중인 위치 — 클릭해 복원",
        "mask_none": "아직 제외한 피크 위치가 없습니다.",
        "mask_restore_all": "모두 복원",
        "mask_err_all": "**{label}**: 피크 마스킹으로 검출된 피크가 모두 제외되었습니다. 하나 이상 복원해야 상 매칭을 실행할 수 있습니다.",
        "mask_err_hint": "**{label}**에 제외한 피크 위치 {n}개가 적용되어 있습니다. 복원하면 다시 분석할 수 있습니다.",
        # ---- periodic table element filter ----
        "pt_open": "주기율표로 원소 선택",
        "pt_dialog_title": "주기율표 원소 필터",
        "pt_mode_label": "선택 모드",
        "pt_mode_required": "필수 포함",
        "pt_mode_allowed": "후보 원소",
        "pt_mode_excluded": "제외 원소",
        "pt_mode_cycle": "순환 클릭",
        "pt_legend_required": "필수",
        "pt_legend_allowed": "후보",
        "pt_legend_excluded": "제외",
        "pt_legend_neutral": "미선택",
        "pt_legend_disabled": "필터 불가",
        "pt_hint_brush": "원소를 클릭하면 ‘{mode}’ 그룹에 넣고, 한 번 더 누르면 뺍니다. 한 원소는 한 그룹에만 들어갑니다.",
        "pt_hint_cycle": "클릭할 때마다 미선택 → 필수 → 후보 → 제외 → 미선택 순서로 바뀝니다.",
        "pt_allow_note": "후보 원소를 하나라도 고르면, 화학식의 모든 원소가 후보 또는 필수 원소일 때만 상이 남습니다.",
        "pt_empty": "선택한 원소가 없습니다. 모든 원소가 허용됩니다.",
        "pt_apply": "적용",
        "pt_clear": "전체 초기화",
        "pt_cancel": "취소",
        # ---- reference-first completeness gate ----
        "completeness_mode": "후보 완전성 검사",
        "comp_strict": "엄격 (기본값)",
        "comp_balanced": "균형",
        "comp_relaxed": "완화 (검사 끔)",
        "comp_help": (
            "측정한 2θ 범위 안에 있는 기준 상의 주요 피크(I ≥ 20% 또는 최강 피크)가 실제 패턴에 없으면 "
            "후보에서 뺍니다. 엄격은 주요 피크 75% 이상과 최강 피크가 필요하고, 균형은 기준을 낮추며, "
            "완화는 이 검사를 끕니다."
        ),
        "comp_rejected_caption": (
            "'{mode}' 완전성 검사에서 측정 범위({lo}–{hi}°) 안의 주요 기준 피크가 빠진 부분 일치 후보 "
            "{n}개를 제외했습니다."
        ),
        "primary_select_label": "잔여 피크 계산에 쓸 주 상 선택",
        # ---- primary / impurity sections ----
        "h_primary_section": "주 상 후보",
        "h_impurity_section": "불순물 상 후보 · 잔여 피크 전용 탐색",
        "h_residual_peaks": "잔여 피크 (주 상 제외 후)",
        "impurity_summary_with_res": (
            "주 상 **{primary}**에 배정된 피크 {n_primary}개를 빼고 남은 잔여 피크 {n_res}개만으로 "
            "불순물 상을 따로 검색했습니다 (잔여 피크 최댓값 = 100%로 재정규화)."
        ),
        "impurity_no_residual": "주 상을 빼고 남는 잔여 피크가 없습니다. 모든 매칭 피크가 주 상으로 설명됩니다.",
        "impurity_none_after_gate": "잔여 피크를 설명하면서 완전성 검사를 통과한 불순물 상이 없습니다.",
        "missing_major_note": "측정 범위 안에서 관측되지 않은 주요 기준 피크: {peaks}",
        "overlay_role_primary": "[주 상]",
        "overlay_role_impurity": "[불순물]",
        # ---- noise / amorphous engine ----
        "scr_low_crystallinity": "나노·저결정성 (고노이즈 · 넓음)",
        "p_snr_k": "SNR 임계값 k (σ 배수)",
        "p_snr_k_help": "배경 위 높이가 k·σ(노이즈 표준편차)를 넘어야 피크로 인정합니다. 낮출수록 약한 피크와 노이즈가 함께 늘어납니다.",
        "p_bg_w_half": "배경 추정 창 반폭 (° 2θ)",
        "p_bg_w_half_help": "SNIP 배경 추정 창의 반폭입니다. 넓은 피크나 나노 결정 시료는 값을 키우세요.",
        "force_match_toggle": "비정질 판정이어도 상 매칭 강행",
        "force_match_help": "비정질·노이즈 패턴으로 판정돼도 상 매칭을 실행합니다. 결과는 오탐 가능성이 크니 참고용으로만 보세요.",
        "ro_crystallinity": "결정성",
        "regime_crystalline": "결정질",
        "regime_low_crystallinity": "저결정성",
        "regime_amorphous": "비정질",
        "regime_na": "해당 없음",
        "sq_noise_line": "최대 SNR {snr} · 노이즈 바닥 σ {sigma}",
        "sq_suppressed": "제거된 노이즈 후보 {n}개",
        "sq_halo_line": "비정질 할로 ~{tt}° (d {d} Å, FWHM {fwhm}°)",
        "sq_ci_line": "겉보기 결정화도 CI {ci}",
        "sq_halo_title": "비정질 할로",
        "ch_noise_band": "노이즈 임계 밴드 (k·σ)",
        "ch_rejected_noise": "제거된 노이즈 후보",
        "ch_rejected_reason": "제외 사유",
        "ch_amorphous_halo": "비정질 할로",
        "ch_matching_skipped": "비정질·노이즈 패턴이라 상 매칭을 건너뛰었습니다",
        "rej_reason_snr": "SNR 미달",
        "rej_reason_width": "폭 부적합 (단일점 스파이크)",
        "rej_reason_halo": "지나치게 넓음 (비정질 할로)",
        "noise_band_toggle": "노이즈 밴드",
        "noise_band_help": "피크 검출에 쓴 k·σ 노이즈 임계 밴드와 제거된 노이즈 후보를 표시합니다.",
        "amorphous_card_title": "비정질 또는 노이즈 지배 패턴",
        "amorphous_card_body": (
            "결정질 Bragg 피크가 노이즈 바닥과 뚜렷이 구별되지 않습니다 (최대 SNR {snr}, 임계값 {k}σ). "
            "엉뚱한 광물 후보가 나오지 않도록 상 매칭을 건너뛰었습니다."
        ),
        "no_peaks_card_body": (
            "노이즈 임계값({k}σ)을 넘는 피크가 없습니다 (제거된 노이즈 후보 {n}개). SNR 임계값을 낮추거나 "
            "상 매칭을 강행해 약한 신호를 확인할 수 있습니다."
        ),
        "btn_force_match": "그래도 상 매칭 강행",
        "noise_bar_label": "노이즈 임계선",
        "noise_down_btn": "내리기 (-0.5)",
        "noise_up_btn": "올리기 (+0.5)",
        "noise_down_help": "노이즈 임계선을 0.5σ 낮춥니다. 더 약한 피크까지 검출하지만 노이즈도 함께 잡힐 수 있습니다.",
        "noise_up_help": "노이즈 임계선을 0.5σ 올립니다. 노이즈 스파이크를 더 강하게 차단합니다.",
        "noise_reset_btn": "기본값",
        "noise_bar_stat": "검출 {det}개 · 제거 {rej}개",
        "el_reset_toast": "새 파일로 변경되어 원소 필터를 초기화했습니다.",
    },
    "en": {
        "page_title": "XRD Peak Analyzer — Battery Materials Screening",
        "app_title": "XRD Peak Analyzer",
        "app_subtitle": "First-pass phase screening & structural diagnostics for battery XRD",
        "lang_label": "Language",
        "scope_note": "First-pass screening only · no Rietveld refinement · open-source reference DB",
        "library_line": "Library {library}",
        "library_line_count": "Library {library} · {count} phases searched after filters",
        "context_line": "Chemistry {chem} · Preset {preset}",
        "sample_line": "Sample <b>{label}</b> · {kind} · λ = {wl} Å · {n} peaks used for matching",
        "kind_profile": "continuous profile",
        "kind_peak_list": "peak list",
        "seg_mode_single": "Single",
        "seg_mode_compare": "Compare",
        "seg_src_demo": "Demo",
        "seg_src_upload": "Upload",
        "seg_scale_linear": "Linear",
        "seg_scale_sqrt": "√I",
        "seg_scale_log": "Log",
        "seg_curve_bg": "Bg-subtracted",
        "seg_curve_raw": "Raw",
        "seg_scope_curated": "Curated · 148",
        "seg_scope_full": "Full DB · 21.6k",
        "y_scale_short": "Y-axis",
        "curve_short": "Curve",
        "cmp_demo_caption": "Compares the NCM622 pristine vs cycled patterns instantly.",
        "sb_settings": "Analysis Settings",
        "jade_toggle": "Include local Jade card DB",
        "jade_help": "Adds the local Jade export cards (data/reference_library.jade_local_exports.json) to the candidate search.",
        "meta_sample": "Sample",
        "meta_wl": "λ",
        "meta_peaks": "Matched peaks",
        "meta_library": "Library",
        "meta_phases": "{count} phases",
        "meta_chem": "Chemistry",
        "meta_preset": "Preset",
        "meta_count": "{n}",
        "ro_ratio_label": "I(003)/I(104)",
        "ro_size_label": "Mean crystallite D",
        "quality_line1": "Score {score}",
        "quality_line2": "Cov {cov} · Sup {sup}",
        "sb_mode": "Analysis Mode",
        "mode_single": "Single Sample Screening",
        "mode_compare": "Multi-Pattern Comparison",
        "sb_input": "Input Source",
        "src_demo": "Built-in Battery Demos",
        "src_upload": "Upload XRD File (.txt, .xy, .csv, .dat, Jade)",
        "demo_select": "Battery demo pattern",
        "upload_single": "XRD pattern or peak list (.txt, .xy, .csv, .dat, Jade)",
        "cmp_demo": "1-Click Demo: NCM622 Pristine vs Cycled",
        "cmp_upload": "Upload 2–4 XRD Files",
        "upload_multi": "2–4 XRD patterns (first file = reference)",
        "upload_too_many": "Only the first 4 files are compared.",
        "sb_scope": "Reference Library Scope",
        "scope_curated": "Battery, Chalcogenide & Oxide Curated (148 phases · Instant)",
        "scope_full": "Full Open Mineral DB (~21.6k phases)",
        "scope_curated_short": "Curated DB",
        "scope_full_short": "Full Open Mineral DB",
        "scope_unified_short": "Unified DB",
        "scope_full_note": "First Full-DB run parses ~120 MB of JSON; pair with the chemistry filter to block unrelated silicate minerals.",
        "scope_unified_note": "Uses the unified Materials Project + COD inorganic + Battery Curated + AMCSD/RRUFF DB (~57k phases). Pair with the Periodic Table filter for faster, cleaner matching.",
        "sb_chem": "Chemistry / Element Filter",
        "chem_preset": "Chemistry preset",
        "chem_all": "All Elements",
        "chem_ncm": "Li-NCM / LCO (Li, Ni, Co, Mn, O)",
        "chem_na": "Na-Cathode (Na, Cr, O)",
        "chem_lis": "Li-S System (Li, S, V, Fe, C, N)",
        "chem_sulfide": "Sulfides & Catalysts (Mo, Ni, Ru, S, etc.)",
        "chem_selenide": "Selenides (Mo, Ni, Ru, Se, etc.)",
        "chem_oxide": "Oxides & Oxyhydroxides (Ni, Mo, V, O, H, etc.)",
        "chem_sse": "Solid Electrolytes SSE (LLZO, LPSCl, LATP, Halide)",
        "chem_sib": "Na-Ion Cathodes SIB (P2/O3, NVP, NFPP, PBA)",
        "chem_si": "Si / Graphite Anode (Si, C)",
        "chem_lfp": "LFP (Li, Fe, P, O)",
        "chem_custom": "Custom",
        "fine_tune": "Fine-tune elements",
        "req_el": "Required Elements",
        "allow_el": "Allowed Only",
        "allow_help": "A phase is kept only if every element in its formula is in this list (or is Required).",
        "excl_el": "Excluded Elements",
        "sb_screening": "Screening Preset & Parameters",
        "screening_preset": "Screening preset",
        "scr_balanced": "Balanced (Default)",
        "scr_strict": "Strict (Noisy Lab Data)",
        "scr_broad_shift": "Broad / Shifted (±0.40°)",
        "scr_sensitive": "Sensitive (Weak Impurities)",
        "wavelength": "Wavelength",
        "wl_custom": "Custom",
        "custom_wl": "Custom wavelength (Å)",
        "wl_note": "Reference 2θ positions (tabulated at Cu Kα 1.5406 Å) are recalculated to the selected wavelength via Bragg's law.",
        "bg_toggle": "Background Subtraction",
        "exotic_toggle": "Exclude Non-Ambient High-Pressure Phases",
        "advanced": "Advanced Parameters",
        "p_tol": "Tolerance (° 2θ)",
        "p_min_rel": "Min Rel. Intensity (%)",
        "p_min_prom": "Min Prominence (%)",
        "p_min_sep": "Min Separation (° 2θ)",
        "p_max_peaks": "Max Peaks",
        "p_top": "Top Phases",
        "p_scherrer_k": "Scherrer K",
        "p_instr_fwhm": "Instrumental FWHM (°)",
        "p_input_kind": "Input kind",
        "kind_auto": "Auto-detect",
        "sb_footer": "Offline · open reference data · no data leaves this session.",
        "focus_sample": "Focus sample (readout, chart & tabs)",
        "ro_primary": "Primary Candidate",
        "ro_quality": "Match Quality",
        "ro_peaks": "Peaks Explained",
        "ro_battery": "Battery Readout",
        "no_match": "No reliable match",
        "no_match_sub": "Relax the element filter or check the input",
        "quality_sub": "Score {score} · Coverage {cov} · Obs. Support {sup}",
        "peaks_sub": "{u} unexplained · {d} detected in total",
        "bat_no_lattice": "Layered (003)/(104) reflections found · lattice fit unavailable",
        "bat_mean_size": "Mean Scherrer size over {n} peaks",
        "bat_impurity": "{n} impurity hint(s)",
        "bat_none": "No layered-oxide signature or profile FWHM",
        "diff_title": "Diffraction Pattern & Reference Stick Overlay",
        "overlay": "Overlay reference sticks (max 5)",
        "y_scale": "Y-axis scale",
        "scale_linear": "Linear",
        "scale_sqrt": "Sqrt",
        "scale_log": "Log10",
        "curve_mode": "Curve",
        "curve_bg": "Bg-subtracted",
        "curve_raw": "Raw",
        "baseline": "Baseline",
        "baseline_help": "Show the estimated background curve when Raw mode is selected.",
        "cap_peaklist": "Peak-list input: observed peaks are drawn as sticks; background and FWHM analysis are unavailable.",
        "cap_bg_off": "Background subtraction is off or the profile is too short, so the raw curve is shown.",
        "h_ranked": "Ranked Candidate Phases",
        "h_score_cmp": "Candidate Score Comparison",
        "no_candidate": "No candidate cleared the confidence gate. Relax the element filter or try the Sensitive preset.",
        "h_matched": "Primary Phase Matched Reflections — {name}",
        "m_obs_2t": "Obs. 2θ (°)",
        "m_ref_2t": "Ref. 2θ (°)",
        "m_d_obs": "d obs (Å)",
        "m_i_obs": "I obs (%)",
        "m_i_ref": "I ref (%)",
        "m_conf": "Confidence",
        "m_note": "Note",
        "h_impurity": "Impurity Candidates",
        "impurity_none": "No secondary phase with unique supporting peaks.",
        "h_unexplained": "Unexplained Peaks",
        "unexplained_none": "All matching peaks are explained by the primary/impurity candidates.",
        "h_warnings": "Warnings & Scientific Disclaimer",
        "disclaimer": (
            "First-pass search-match screening only. Confirm final phase identity with full CIF "
            "Rietveld refinement and domain constraints (no K-alpha2 stripping or quantitative phase fraction)."
        ),
        "h_peak_table": "Peak Table",
        "peaks_used": "{m} matching peaks used out of {d} detected.",
        "full_text": "Full Text Report (preview)",
        "h_layered": "Layered Oxide Structure Panel",
        "split_006": "(006)/(102) split",
        "split_108": "(108)/(110) split",
        "help_ratio": "≥ 1.2 indicates low Li⁺/Ni²⁺ cation mixing and a well-ordered layered structure.",
        "help_split": "A clearly resolved doublet indicates well-developed hexagonal layered ordering.",
        "help_ca": "Above ≈ 4.90 (ideal cubic close-packing = 4.899) is consistent with an α-NaFeO₂-type layered lattice.",
        "bullet_peaks": "(003) at {p003} · (104) at {p104} 2θ.",
        "bullet_doublet": (
            "Clearly split (006)/(102) and (108)/(110) doublets indicate a well-developed hexagonal layered "
            "ordering; merged doublets suggest cubic-like disorder or severe broadening."
        ),
        "bullet_ca": "c/a above ≈ 4.90 (ideal cubic close-packing = 4.899) is consistent with a layered α-NaFeO₂-type lattice.",
        "bullet_lattice": "Lattice fit used {n} indexed reflections (least squares on 1/d², hexagonal setting).",
        "no_layered": (
            "No layered-oxide (R-3m) signature detected for the primary candidate, so I(003)/I(104), "
            "doublet splitting and hexagonal lattice estimates are not reported."
        ),
        # ---- LMR honeycomb superlattice ----
        "ro_superlattice_on": "Superlattice {pos}° · {pct}%",
        "ro_superlattice_on_nopct": "Superlattice at {pos}°",
        "h_superlattice": "LMR Honeycomb Superlattice (20–25°)",
        "superlattice_metric_label": "Superlattice I(20–25°)/I(003)",
        "superlattice_help": (
            "Weak reflections at Cu Kα-equivalent 20–25° (d ≈ 4.4–3.6 Å) in Li-rich layered oxides (LMR/OLO) "
            "come from C2/m (Li₂MnO₃-type) honeycomb ordering of Li⁺ and Mn⁴⁺ (LiMn₆) within the transition-metal "
            "layers. Stacking faults broaden and weaken them, so treat the intensity as a relative ordering indicator."
        ),
        "superlattice_detected_note": (
            "C2/m honeycomb superlattice reflection at {pos}° (d = {d} Å) · I/I(003) = {pct}% · "
            "SNR {snr} · source: {src}."
        ),
        "superlattice_not_detected_note": (
            "LMR candidate, but no clear 20–25° honeycomb superlattice was resolved: stacking faults may broaden it "
            "below the noise floor, or Li₂MnO₃-type ordering is weak."
        ),
        "superlattice_src_detected_peak": "detected peak list",
        "superlattice_src_profile_window": "profile-window search (weak hump below the peak threshold)",
        # ---- olivine LFP / LMFP ----
        "ro_lfp_label": "Olivine LFP cell volume V",
        "ro_lfp_state_pure_lfp": "Single-phase LiFePO₄",
        "ro_lfp_state_two_phase_lfp_fp": "LiFePO₄ + FePO₄ two-phase",
        "ro_lfp_state_delithiated_fp": "Delithiated FePO₄",
        "ro_lfp_state_olivine_lmfp": "Olivine LMFP",
        "ro_lfp_state_other_olivine": "Minor olivine phase",
        "h_lfp": "Olivine LFP / LMFP Structural Panel (Pnma)",
        "lfp_ratio_label": "I(020)/I(200)",
        "lfp_volume_label": "Unit-cell volume V",
        "lfp_phase_state_label": "Phase state (LiFePO₄ / FePO₄)",
        "lfp_help_ratio": (
            "Intensity ratio of the (020) and (200) reflections. A large deviation from the reference card suggests "
            "b-axis preferred orientation of platelet particles (Li⁺ diffuses along [010])."
        ),
        "lfp_help_vol": (
            "Orthorhombic Pnma cell volume V = a·b·c. LiFePO₄ ≈ 291 Å³, FePO₄ (heterosite) ≈ 272 Å³; "
            "Mn substitution (LMFP) expands V."
        ),
        "lfp_lattice_bullet": "Lattice fit used {n} indexed reflections (least squares on 1/d², orthorhombic Pnma). Reference phase: {phase}.",
        "lfp_peaks_note": "(020) at {p020} · (200) at {p200} 2θ.",
        "lfp_pure_ok": "No FePO₄ marker reflections: consistent with single-phase olivine LiFePO₄.",
        "lfp_two_phase_warn": (
            "LiFePO₄/FePO₄ (heterosite) two-phase coexistence (second-phase marker reflections: {peaks}) — "
            "partial charge or incomplete lithiation."
        ),
        "lfp_delithiated_note": "The primary phase is delithiated FePO₄ (heterosite): fully charged or chemically delithiated sample.",
        "lfp_lmfp_note": "Classified as a Mn-containing olivine (LMFP); the cell volume tracks the Mn/Fe ratio.",
        "lfp_other_olivine_note": "The olivine phase appears only as a minor (impurity) candidate, not the primary; treat the state as indicative.",
        "lfp_impurity_hints": "Possible synthesis impurities: {hints}",
        "h_scherrer": "Scherrer Crystallite Size & FWHM",
        "scherrer_caption": (
            "D = Kλ / (β cos θ) with K = {k}, λ = {wl} Å, instrumental FWHM = {instr}° removed. Strain broadening "
            "is not separated (use Williamson–Hall for that), so D is a lower-bound estimate."
        ),
        "compare_switch": (
            "Switch to **Multi-Pattern Comparison** in the sidebar to stack 2–4 patterns and quantify "
            "peak shifts (Δ2θ, Δd) and battery metrics across samples."
        ),
        "compare_demo_btn": "Run 1-Click Demo: NCM622 Pristine vs Cycled",
        "compare_need_two": "Upload at least 2 files (the first file is used as the reference).",
        "cmp_offset": "Vertical offset (%)",
        "cmp_normalize": "Normalize",
        "cmp_guides": "Dotted guides mark the strongest peaks of the reference sample **{label}**.",
        "h_shift": "Peak Shift Table (vs reference)",
        "only_shifted": "Show shifted peaks only",
        "dl_shift": "Download shift table (CSV)",
        "no_ref_peaks": "No reference peaks available for shift comparison.",
        "h_metric_cmp": "Sample Metric Comparison",
        "metric_caption": (
            "A lower I(003)/I(104), larger c, and broader FWHM after cycling are typical signatures of increased "
            "Li⁺/Ni²⁺ mixing, lattice expansion and microstrain/particle cracking — confirm with Rietveld refinement."
        ),
        "tab_phase": "Phase Identification",
        "tab_peaks": "Peaks & Scherrer",
        "tab_battery": "Battery Diagnostics",
        "tab_compare": "Multi-Pattern Compare",
        "tab_focus_phase": "Focus Sample: Phase & Peaks",
        "tab_focus_battery": "Focus Sample: Battery",
        "dl_title": "Download Results",
        "dl_csv": "Peaks CSV",
        "dl_html": "HTML Report",
        "dl_txt": "TXT Report",
        "dl_json": "JSON Report",
        "footnote": (
            "XRD Peak Analyzer · first-pass search-match screening with open reference data. Results are "
            "candidates for expert review, not confirmed phase identification."
        ),
        "empty_compare": "Upload 2–4 XRD files in the sidebar, or choose the 1-click NCM622 Pristine vs Cycled demo.",
        "empty_single": "Upload an XRD pattern (.txt, .xy, .csv, .dat or Jade export) or pick a built-in battery demo.",
        "spin_full": "Loading the full open mineral DB (first run can take a minute)…",
        "spin_curated": "Screening against the reference library…",
        "spin_unified": "Matching phases against the unified DB… (~10s on first load)",
        "err_value": "**{label}** could not be analyzed: {exc}",
        "err_unexpected": "**{label}** failed unexpectedly: {exc}",
        "ch_intensity_linear": "Intensity (%, linear)",
        "ch_intensity_sqrt": "√Intensity (sqrt scale)",
        "ch_intensity_log": "log₁₀ Intensity (%)",
        "ch_measured_bg": "Measured (bg-subtracted)",
        "ch_measured_raw": "Measured (raw)",
        "ch_measured": "Measured",
        "ch_baseline": "Estimated baseline",
        "ch_peaklist": "Observed peak list",
        "ch_peaks_suffix": "{role} peaks",
        "ch_role": "Role",
        "ch_iref": "I_ref (%)",
        "ch_select_ref": "Select reference phases to overlay stick patterns",
        "ch_no_candidate": "No phase candidate cleared the confidence gate.",
        "ch_value01": "Value (0–1)",
        "ch_formula": "Formula",
        "ch_matched_peaks": "Matched peaks",
        "ch_no_fwhm": "FWHM / Scherrer analysis requires a continuous profile (not a peak list).",
        "ch_net_fwhm": "Net FWHM",
        "ch_size_axis": "Crystallite size D (nm)",
        "ch_scherrer_d": "Scherrer D (nm)",
        "ch_mean_d": "Mean D = {d:.1f} nm",
        "ch_no_patterns": "No patterns to compare.",
        "ch_norm_axis": "Normalized intensity (%) + offset",
        "ch_net_axis": "Net intensity (counts) + offset",
        "ch_score": "Score",
        "ch_coverage": "Coverage",
        "ch_support": "Obs. Support",
        "ch_excluded_peaks": "Excluded peaks (masked)",
        "ch_excluded_status": "Status: excluded from phase matching",
        "ch_orig_intensity": "Original I",
        "mask_title": "Peak exclusion · substrate / carbon masking",
        "mask_title_n": "Peak exclusion · substrate / carbon masking ({n} masked)",
        "mask_caption": (
            "Known substrate or carbon peaks are removed before phase matching. The strongest remaining "
            "peak is re-normalized to 100%; peaks within ±{tol}° of a masked position are dropped."
        ),
        "mask_presets": "Quick substrate / carbon presets",
        "mask_preset_carbon": "Carbon / Graphite (002) ~26.5°",
        "mask_preset_al": "Al foil (111)/(200) ~38.5°, 44.7°",
        "mask_preset_cu": "Cu foil (111)/(200) ~43.3°, 50.4°",
        "mask_detected": "Peaks used for matching — click to exclude",
        "mask_detected_cap": "Showing the {n} strongest peaks.",
        "mask_custom": "Custom 2θ (°)",
        "mask_add": "Add",
        "mask_excluded": "Masked positions — click to restore",
        "mask_none": "No peak positions are masked yet.",
        "mask_restore_all": "Restore all",
        "mask_err_all": "**{label}**: every detected peak was excluded by peak masking. Restore one or more peaks to run phase matching.",
        "mask_err_hint": "**{label}** has {n} masked peak position(s). Restoring them lets the analysis run again.",
        "pt_open": "Select on Periodic Table",
        "pt_dialog_title": "Periodic Table Element Filter",
        "pt_mode_label": "Selection mode",
        "pt_mode_required": "Required",
        "pt_mode_allowed": "Allowed",
        "pt_mode_excluded": "Excluded",
        "pt_mode_cycle": "Cycle",
        "pt_legend_required": "Required",
        "pt_legend_allowed": "Allowed",
        "pt_legend_excluded": "Excluded",
        "pt_legend_neutral": "Neutral",
        "pt_legend_disabled": "Not filterable",
        "pt_hint_brush": "Click an element to put it in ‘{mode}’; click again to remove it. Each element belongs to one group only.",
        "pt_hint_cycle": "Each click cycles Neutral → Required → Allowed → Excluded → Neutral.",
        "pt_allow_note": "Once any Allowed element is set, a phase is kept only if every element in its formula is Allowed or Required.",
        "pt_empty": "No elements selected — every element is allowed.",
        "pt_apply": "Apply",
        "pt_clear": "Clear all",
        "pt_cancel": "Cancel",
        "completeness_mode": "Candidate Completeness",
        "comp_strict": "Strict (Default)",
        "comp_balanced": "Balanced",
        "comp_relaxed": "Relaxed (gate off)",
        "comp_help": (
            "Rejects a candidate when its major reference peaks (I ≥ 20% or the strongest peak) inside the "
            "measured 2θ range are missing from the pattern. Strict needs ≥ 75% of major peaks plus the "
            "strongest one, Balanced is looser, Relaxed turns the check off."
        ),
        "comp_rejected_caption": (
            "The '{mode}' completeness check excluded {n} partial match(es) missing major reference peaks "
            "inside the measured range ({lo}–{hi}°)."
        ),
        "primary_select_label": "Primary phase used for residual subtraction",
        "h_primary_section": "Primary Phase Candidates",
        "h_impurity_section": "Impurity Phase Candidates · Residual-Only Search",
        "h_residual_peaks": "Residual Peaks (after primary subtraction)",
        "impurity_summary_with_res": (
            "Subtracted {n_primary} peak(s) assigned to the primary **{primary}** and searched impurity phases "
            "against the remaining {n_res} residual peak(s) only (re-normalized to the strongest residual = 100%)."
        ),
        "impurity_no_residual": "No residual peaks remain after subtracting the primary phase — every matching peak is explained.",
        "impurity_none_after_gate": "No impurity phase explains the residual peaks while passing the completeness check.",
        "missing_major_note": "Major reference peaks not observed inside the measured range: {peaks}",
        "overlay_role_primary": "[Primary]",
        "overlay_role_impurity": "[Impurity]",
        "scr_low_crystallinity": "Nanocrystalline / Low-Crystallinity",
        "p_snr_k": "SNR threshold k (× σ)",
        "p_snr_k_help": "A peak must rise more than k·σ (noise standard deviation) above the background. Lower values admit weaker peaks and more noise.",
        "p_bg_w_half": "Background window half-width (° 2θ)",
        "p_bg_w_half_help": "Half-width of the SNIP background window. Increase it for broad or nanocrystalline peaks.",
        "force_match_toggle": "Force phase matching on amorphous patterns",
        "force_match_help": "Runs phase matching even when the pattern is classified as amorphous / noise-only. Treat any hit as a likely false positive.",
        "ro_crystallinity": "Crystallinity",
        "regime_crystalline": "Crystalline",
        "regime_low_crystallinity": "Low-crystallinity",
        "regime_amorphous": "Amorphous",
        "regime_na": "n/a",
        "sq_noise_line": "Max SNR {snr} · noise floor σ {sigma}",
        "sq_suppressed": "{n} noise candidate(s) suppressed",
        "sq_halo_line": "Amorphous halo ~{tt}° (d {d} Å, FWHM {fwhm}°)",
        "sq_ci_line": "Apparent CI {ci}",
        "sq_halo_title": "Amorphous halo",
        "ch_noise_band": "Noise threshold band (k·σ)",
        "ch_rejected_noise": "Suppressed noise candidates",
        "ch_rejected_reason": "Reason",
        "ch_amorphous_halo": "Amorphous halo",
        "ch_matching_skipped": "Amorphous / noise-only pattern — phase matching skipped",
        "rej_reason_snr": "below SNR threshold",
        "rej_reason_width": "too narrow (single-point spike)",
        "rej_reason_halo": "too broad (amorphous halo)",
        "noise_band_toggle": "Noise band",
        "noise_band_help": "Show the k·σ detection band used for peak picking and the suppressed noise candidates.",
        "amorphous_card_title": "Amorphous or noise-dominated pattern",
        "amorphous_card_body": (
            "No crystalline Bragg peak stands clearly above the noise floor (max SNR {snr}, threshold {k}σ). "
            "Phase matching was skipped to avoid false mineral hits."
        ),
        "no_peaks_card_body": (
            "No peak cleared the noise threshold ({k}σ; {n} noise candidate(s) suppressed). Lower the SNR "
            "threshold or force phase matching to inspect weak features."
        ),
        "btn_force_match": "Force phase matching anyway",
        "noise_bar_label": "Noise threshold",
        "noise_down_btn": "Lower (-0.5)",
        "noise_up_btn": "Raise (+0.5)",
        "noise_down_help": "Lower the noise threshold by 0.5σ to admit weaker peaks (may include more noise).",
        "noise_up_help": "Raise the noise threshold by 0.5σ to suppress more noise spikes.",
        "noise_reset_btn": "Reset",
        "noise_bar_stat": "{det} peaks · {rej} suppressed",
        "el_reset_toast": "Element filter reset for the new file.",
    },
}


DEMO_LABELS: dict[str, dict[str, str]] = {
    "ko": {
        "NCM622 Pristine": "NCM622 초기 양극 (Pristine)",
        "NCM622 Cycled": "NCM622 사이클 후 양극 (Cycled)",
        "NaCrO2-rGO": "NaCrO₂-rGO 나트륨 양극",
        "Graphite-2H": "흑연-2H 음극 (Graphite)",
        "NaCrO2 Peak List": "NaCrO₂ 피크 리스트 (Peak list)",
    },
    "en": {},
}


def demo_label(name: str, lang: str | None) -> str:
    return DEMO_LABELS[normalize_lang(lang)].get(name, name)


def normalize_lang(lang: str | None) -> str:
    return lang if lang in LANGS else DEFAULT_LANG


def t(lang: str | None, key: str, **kwargs: Any) -> str:
    """Translate ``key``; falls back to English, then to the key itself."""
    table = TRANSLATIONS[normalize_lang(lang)]
    text = table.get(key, TRANSLATIONS["en"].get(key, key))
    return text.format(**kwargs) if kwargs else text


# ----------------------------------------------------------------------------- tables
_COLUMN_RENAMES: dict[str, dict[str, str]] = {
    "en": {
        "2theta (deg)": "2θ (°)",
        "d (A)": "d (Å)",
        "Rel.I (%)": "Rel. I (%)",
        "FWHM (deg)": "FWHM (°)",
        "Primary/Impurity (hkl)": "hkl",
        "Unique 2theta (deg)": "Unique 2θ (°)",
        "Ref 2theta (deg)": "Ref 2θ (°)",
        "Sample 2theta (deg)": "Sample 2θ (°)",
        "Delta 2theta (deg)": "Δ2θ (°)",
        "Delta d (A)": "Δd (Å)",
        "Rel.I Change (%)": "ΔRel. I (%)",
        "a (A)": "a (Å)",
        "c (A)": "c (Å)",
        "Mean FWHM (deg)": "Mean FWHM (°)",
        "Residual Peaks": "Residual 2θ (°)",
        "Orig Rel.I (%)": "Orig. Rel. I (%)",
        "Residual Rel.I (%)": "Residual Rel. I (%)",
    },
    "ko": {
        "Rank": "순위",
        "Phase": "상 이름",
        "Formula": "화학식",
        "Category": "분류",
        "Score": "Score(종합 점수)",
        "Coverage": "Coverage(기준 피크 일치율)",
        "Obs. Support": "Obs. Support(측정 강도 설명률)",
        "Matched Peaks": "일치 피크 수",
        "Tier": "신뢰 수준",
        "2theta (deg)": "2θ (°)",
        "d (A)": "d (Å)",
        "Rel.I (%)": "상대 강도 (%)",
        "FWHM (deg)": "FWHM 반치폭 (°)",
        "Scherrer D (nm)": "Scherrer 결정립 크기 D (nm)",
        "Role": "역할",
        "Primary/Impurity (hkl)": "hkl",
        "Candidate Assignments": "후보 지정 (상 · hkl)",
        "Unique 2theta (deg)": "고유 피크 2θ (°)",
        "Sample": "시료",
        "Ref 2theta (deg)": "기준 2θ (°)",
        "Sample 2theta (deg)": "시료 2θ (°)",
        "Delta 2theta (deg)": "Δ2θ (°)",
        "Delta d (A)": "Δd (Å)",
        "Rel.I Change (%)": "상대 강도 변화 (%)",
        "Status": "상태",
        "Primary Candidate": "1순위 후보 상",
        "a (A)": "a (Å)",
        "c (A)": "c (Å)",
        "Mean FWHM (deg)": "평균 FWHM (°)",
        "Mean Scherrer D (nm)": "평균 Scherrer D (nm)",
        "Phase ID": "상 ID",
        "Major Peaks": "주요 피크 일치",
        "Missing Major": "누락 주요 피크",
        "Residual Peaks": "잔여 피크 2θ (°)",
        "Overlapped": "주 상과 겹친 피크",
        "Orig Rel.I (%)": "원 상대 강도 (%)",
        "Residual Rel.I (%)": "잔여 상대 강도 (%)",
        "Assigned Impurity": "배정된 불순물 (hkl)",
    },
}


def get_column_renames(lang: str | None) -> dict[str, str]:
    return dict(_COLUMN_RENAMES[normalize_lang(lang)])


def col(lang: str | None, key: str) -> str:
    """Display name of a core column key (identity if it is not renamed)."""
    return _COLUMN_RENAMES[normalize_lang(lang)].get(key, key)


QUALITY_LABELS: dict[str, dict[str, str]] = {
    "ko": {
        "strong": "높은 일치",
        "moderate": "중간 일치",
        "tentative": "낮은 일치",
        "none": "후보 없음",
    },
    "en": {
        "strong": "Strong Match",
        "moderate": "Moderate Match",
        "tentative": "Tentative Match",
        "none": "No Match",
    },
}
_QUALITY_LABEL_TO_TIER = {label: tier for tier, label in QUALITY_LABELS["en"].items()}


def quality_label(tier: str, lang: str | None) -> str:
    return QUALITY_LABELS[normalize_lang(lang)].get(tier, QUALITY_LABELS[normalize_lang(lang)]["none"])


ROLE_LABELS: dict[str, dict[str, str]] = {
    "ko": {"Primary": "주상", "Impurity": "불순물 후보", "Unexplained": "미설명", "Candidate": "후보"},
    "en": {"Primary": "Primary", "Impurity": "Impurity", "Unexplained": "Unexplained", "Candidate": "Candidate"},
}


def role_label(role: str, lang: str | None) -> str:
    return ROLE_LABELS[normalize_lang(lang)].get(role, role)


_STATUS_KO = {"Shifted": "이동", "Aligned": "정렬", "Impurity": "불순물", "Unexplained": "미설명"}
_NOT_MATCHED_RE = re.compile(r"^Not matched vs (.+)$")


def status_label(status: Any, lang: str | None) -> Any:
    if normalize_lang(lang) == "en" or not isinstance(status, str):
        return status
    m = _NOT_MATCHED_RE.match(status)
    if m:
        return f"{m.group(1)} 대비 미일치"
    return _STATUS_KO.get(status, status)


_CELL_KO = {"No library assignment": "라이브러리 지정 없음", "Overlaps primary": "주상과 겹침", "No Match": "일치 후보 없음"}


def localize_rows(rows: Iterable[dict[str, Any]], lang: str | None) -> list[dict[str, Any]]:
    """Translate categorical cell values (Role, Tier, Status, …) and rename columns for display."""
    lang = normalize_lang(lang)
    renames = _COLUMN_RENAMES[lang]
    out: list[dict[str, Any]] = []
    for row in rows:
        new: dict[str, Any] = {}
        for key, value in row.items():
            if key == "Role":
                value = role_label(value, lang)
            elif key == "Tier" and value in _QUALITY_LABEL_TO_TIER:
                value = quality_label(_QUALITY_LABEL_TO_TIER[value], lang)
            elif key == "Status":
                value = status_label(value, lang)
            elif lang == "ko" and isinstance(value, str) and value in _CELL_KO:
                value = _CELL_KO[value]
            new[renames.get(key, key)] = value
        out.append(new)
    return out


# ----------------------------------------------------------------------------- battery & warnings
def format_cation_mixing_note(diag: dict[str, Any], lang: str | None) -> str:
    """Localized version of ``battery_metrics.analyze_layered_oxide``'s cation-mixing note."""
    lang = normalize_lang(lang)
    ratio = diag.get("i003_i104_ratio")
    if ratio is None:
        return ("산출 불가 — (003)과 (104) 반사가 모두 필요합니다." if lang == "ko"
                else "Unavailable (both (003) and (104) reflections required).")
    if diag.get("is_sodium_layered"):
        if lang == "ko":
            return (f"O3-NaCrO₂ (003)/(104) 강도비 = {ratio:.2f} — c축 배향(texture)과 층간 적층 상태를 "
                    "반영하는 지표입니다.")
        return (f"O3-NaCrO₂ (003)/(104) intensity ratio = {ratio:.2f} "
                "(tracks c-axis texture / interlayer stacking).")
    if ratio >= 1.2:
        if lang == "ko":
            return (f"I(003)/I(104) = {ratio:.2f} (≥ 1.20): Li⁺/Ni²⁺ 양이온 혼합이 적은 양호한 "
                    "층상 R-3m 구조입니다.")
        return (f"I(003)/I(104) = {ratio:.2f} (≥ 1.20): Low Li⁺/Ni²⁺ cation mixing, "
                "well-ordered layered R-3m structure.")
    if lang == "ko":
        return (f"I(003)/I(104) = {ratio:.2f} (< 1.20): Li⁺/Ni²⁺ 양이온 혼합이 늘었거나 "
                "우선 배향(preferred orientation)의 영향일 수 있습니다.")
    return (f"I(003)/I(104) = {ratio:.2f} (< 1.20): Elevated Li⁺/Ni²⁺ cation mixing "
            "or preferred orientation risk.")


_WARNING_PATTERNS_KO: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"^Ignored (\d+) out-of-range row\(s\) outside .*? during parsing\.$"),
     "파싱 중 2θ 0.5–179.5° 범위를 벗어난 행 {0}개를 무시했습니다."),
    (re.compile(r"^(\d+) peaks were initially detected\..*$"),
     "처음 검출된 피크가 {0}개로, 상 매칭에 쓰기에는 지나치게 많습니다. 노이즈나 배경의 물결까지 피크로 "
     "잡혔을 가능성이 큽니다."),
    (re.compile(r"^Only the (\d+) strongest separated peaks were used for matching\.$"),
     "서로 분리된 가장 강한 피크 {0}개만 매칭에 사용했습니다."),
    (re.compile(r"^Only ([\d.]+%) of matching-peak intensity is explained by the best library match\..*$"),
     "매칭 피크 강도의 {0}만 1순위 라이브러리 후보로 설명됩니다. 참조 라이브러리가 아직 불완전하거나 "
     "다상(multiphase) 시료일 수 있습니다."),
    (re.compile(r"^Top phase names should be treated as nearest library candidates.*$"),
     "상위 후보 이름은 확정된 상이 아니라 라이브러리에서 가장 가까운 후보로 보아야 합니다."),
    (re.compile(r"^No reliable phase candidate cleared the confidence gate\. Nearest low-confidence match was "
                r"(.+) \(score ([\d.]+), matched peaks (\d+)\)\.$"),
     "신뢰 기준을 통과한 상 후보가 없습니다. 가장 가까운 저신뢰 후보는 {0} (점수 {1}, 일치 피크 {2}개)입니다."),
    (re.compile(r"^Excluded (\d+) peak\(s\) near masked 2theta position\(s\) (.+) deg before phase matching\.$"),
     "상 매칭 전에 제외 위치({1}°) 근처의 피크 {0}개를 뺐습니다."),
    (re.compile(r"^All (\d+) partial match\(es\) were excluded by the '(\w+)' completeness check because key "
                r"reference peaks were missing in (-?[\d.]+)–(-?[\d.]+) deg\..*$"),
     "부분 일치 후보 {0}개가 모두 '{1}' 완전성 검사에서 제외되었습니다. 측정 범위 {2}–{3}° 안의 주요 기준 "
     "피크가 패턴에 없었기 때문입니다. 후보 완전성 검사를 균형/완화로 바꾸거나 허용 오차를 넓혀 보세요."),
    (re.compile(r"^Amorphous or noise-dominated XRD pattern detected \(max SNR ([\d.]+), halo ~([\d.]+) deg, "
                r"(\d+) noise fluctuation\(s\) suppressed\)\..*$"),
     "비정질 또는 노이즈가 지배하는 XRD 패턴입니다 (최대 SNR {0}, 비정질 할로 ~{1}°, 노이즈 요동 {2}개 제거). "
     "엉뚱한 광물 후보가 나오지 않도록 상 매칭을 건너뛰었습니다."),
    (re.compile(r"^Amorphous or noise-dominated XRD pattern detected \(max SNR ([\d.]+), "
                r"(\d+) noise fluctuation\(s\) suppressed\)\..*$"),
     "비정질 또는 노이즈가 지배하는 XRD 패턴입니다 (최대 SNR {0}, 노이즈 요동 {1}개 제거). "
     "엉뚱한 광물 후보가 나오지 않도록 상 매칭을 건너뛰었습니다."),
    (re.compile(r"^No peaks cleared the SNR threshold \(([\d.]+) sigma; (\d+) noise fluctuation\(s\) "
                r"suppressed\)\..*$"),
     "SNR 임계값({0}σ)을 넘은 피크가 없습니다 (노이즈 요동 {1}개 제거). SNR 임계값을 낮추거나 상 매칭 강행을 "
     "켜서 약한 신호를 확인해 보세요."),
    (re.compile(r"^Low-crystallinity or noisy XRD pattern \(max SNR ([\d.]+)\)\..*$"),
     "저결정성이거나 노이즈가 많은 XRD 패턴입니다 (최대 SNR {0}). SNR 때문에 관측되지 않는 기준 피크가 있을 수 "
     "있으니 후보 상은 신중하게 해석하세요."),
]


def translate_warning(text: str, lang: str | None) -> str:
    """Translate known analysis warnings; unknown messages are returned unchanged."""
    if normalize_lang(lang) == "en":
        return text
    for pattern, template in _WARNING_PATTERNS_KO:
        m = pattern.match(text.strip())
        if m:
            return template.format(*m.groups())
    return text
