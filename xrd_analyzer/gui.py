from __future__ import annotations

import json
import math
import os
from pathlib import Path
import sys
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

try:
    from .analysis import run_analysis
    from .models import AnalysisReport, PhaseMatch
    from .paths import app_base_dir, default_outputs_dir, default_reference_path
    from .reporting import format_report
except ImportError:
    package_root = Path(__file__).resolve().parents[1]
    if str(package_root) not in sys.path:
        sys.path.insert(0, str(package_root))
    from xrd_analyzer.analysis import run_analysis
    from xrd_analyzer.models import AnalysisReport, PhaseMatch
    from xrd_analyzer.paths import app_base_dir, default_outputs_dir, default_reference_path
    from xrd_analyzer.reporting import format_report


COLORS = {
    "bg": "#f4f7fb",
    "surface": "#ffffff",
    "surface_alt": "#eef4ff",
    "border": "#d7dfec",
    "text": "#10243e",
    "muted": "#5f728c",
    "accent": "#2563eb",
    "accent_dark": "#1d4ed8",
    "accent_soft": "#dbeafe",
    "success": "#0f9f6e",
    "warning": "#c98512",
    "danger": "#c2410c",
    "chart_line": "#2563eb",
    "chart_peak": "#0f9f6e",
    "chart_primary": "#2563eb",
    "chart_impurity_a": "#f97316",
    "chart_impurity_b": "#dc2626",
    "chart_grid": "#d9e2ef",
}


class SummaryCard(tk.Frame):
    def __init__(self, parent: tk.Widget, title: str) -> None:
        super().__init__(
            parent,
            bg=COLORS["surface"],
            highlightthickness=1,
            highlightbackground=COLORS["border"],
            padx=16,
            pady=14,
        )
        self.title_label = tk.Label(
            self,
            text=title,
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI Semibold", 10),
        )
        self.title_label.pack(anchor="w")
        self.value_label = tk.Label(
            self,
            text="-",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Segoe UI Semibold", 17),
            wraplength=220,
            justify="left",
        )
        self.value_label.pack(anchor="w", pady=(8, 4))
        self.caption_label = tk.Label(
            self,
            text="",
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI", 9),
            wraplength=220,
            justify="left",
        )
        self.caption_label.pack(anchor="w")

    def set(self, value: str, caption: str = "", color: str | None = None) -> None:
        self.value_label.configure(text=value, fg=color or COLORS["text"])
        self.caption_label.configure(text=caption)


class XRDAnalyzerApp:
    def __init__(self, root: tk.Tk, startup_input: Path | None = None) -> None:
        self.root = root
        self.root.title("XRD Peak Analyzer")
        self.root.geometry("1320x900")
        self.root.minsize(1100, 760)
        self.root.configure(bg=COLORS["bg"])

        self.last_report: AnalysisReport | None = None
        self.last_report_text = ""
        self._visual_redraw_job: str | None = None

        self.input_path_var = tk.StringVar(value=str(startup_input) if startup_input else "")
        self.reference_path_var = tk.StringVar(value=str(default_reference_path()))
        self.kind_var = tk.StringVar(value="auto")
        self.wavelength_var = tk.StringVar(value="1.5406")
        self.min_intensity_var = tk.StringVar(value="5.0")
        self.min_prominence_var = tk.StringVar(value="3.0")
        self.min_separation_var = tk.StringVar(value="0.25")
        self.tolerance_var = tk.StringVar(value="0.25")
        self.top_phases_var = tk.StringVar(value="5")
        self.max_peaks_var = tk.StringVar(value="30")
        self.status_var = tk.StringVar(
            value="TXT 파일을 고른 뒤 Analyze를 누르면 메인 상, 불순물 후보, 그래프를 한 번에 보여줍니다."
        )

        self.summary_cards: dict[str, SummaryCard] = {}
        self.primary_text: tk.Text
        self.secondary_text: tk.Text
        self.report_text: tk.Text
        self.pattern_canvas: tk.Canvas
        self.score_canvas: tk.Canvas
        self.candidate_tree: ttk.Treeview
        self.peak_tree: ttk.Treeview

        self._configure_style()
        self._build_ui()
        self._clear_results()

        self.root.bind("<F5>", lambda _event: self.run_analysis())
        self.root.bind("<Control-Return>", lambda _event: self.run_analysis())

    def _configure_style(self) -> None:
        style = ttk.Style(self.root)
        style.theme_use("clam")
        style.configure(".", font=("Segoe UI", 10))
        style.configure("TFrame", background=COLORS["bg"])
        style.configure("Surface.TFrame", background=COLORS["surface"])
        style.configure(
            "TNotebook",
            background=COLORS["bg"],
            borderwidth=0,
        )
        style.configure(
            "TNotebook.Tab",
            padding=(16, 10),
            background=COLORS["surface_alt"],
            foreground=COLORS["muted"],
        )
        style.map(
            "TNotebook.Tab",
            background=[("selected", COLORS["surface"])],
            foreground=[("selected", COLORS["text"])],
        )
        style.configure(
            "Accent.TButton",
            background=COLORS["accent"],
            foreground="#ffffff",
            padding=(16, 10),
            borderwidth=0,
            font=("Segoe UI Semibold", 10),
        )
        style.map(
            "Accent.TButton",
            background=[("active", COLORS["accent_dark"]), ("pressed", COLORS["accent_dark"])],
            foreground=[("active", "#ffffff"), ("pressed", "#ffffff")],
        )
        style.configure(
            "Secondary.TButton",
            background=COLORS["surface_alt"],
            foreground=COLORS["text"],
            padding=(12, 9),
            borderwidth=0,
        )
        style.map(
            "Secondary.TButton",
            background=[("active", COLORS["accent_soft"])],
            foreground=[("active", COLORS["text"])],
        )
        style.configure(
            "TEntry",
            fieldbackground=COLORS["surface"],
            bordercolor=COLORS["border"],
            lightcolor=COLORS["border"],
            darkcolor=COLORS["border"],
            padding=6,
        )
        style.configure(
            "TCombobox",
            fieldbackground=COLORS["surface"],
            bordercolor=COLORS["border"],
            lightcolor=COLORS["border"],
            darkcolor=COLORS["border"],
            padding=5,
        )
        style.configure(
            "Treeview",
            background=COLORS["surface"],
            fieldbackground=COLORS["surface"],
            foreground=COLORS["text"],
            rowheight=28,
            bordercolor=COLORS["border"],
        )
        style.configure(
            "Treeview.Heading",
            background=COLORS["surface_alt"],
            foreground=COLORS["text"],
            relief="flat",
            padding=6,
            font=("Segoe UI Semibold", 10),
        )
        style.map("Treeview", background=[("selected", COLORS["accent_soft"])])

    def _build_ui(self) -> None:
        self.root.columnconfigure(0, weight=1)
        self.root.rowconfigure(1, weight=1)

        header = tk.Frame(self.root, bg=COLORS["bg"], padx=18, pady=18)
        header.grid(row=0, column=0, sticky="ew")
        header.columnconfigure(0, weight=1)

        hero = tk.Frame(
            header,
            bg=COLORS["surface"],
            highlightthickness=1,
            highlightbackground=COLORS["border"],
            padx=22,
            pady=18,
        )
        hero.grid(row=0, column=0, sticky="ew")
        hero.columnconfigure(0, weight=1)

        tk.Label(
            hero,
            text="XRD Peak Analyzer",
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Segoe UI Semibold", 20),
        ).grid(row=0, column=0, sticky="w")
        tk.Label(
            hero,
            text=(
                "메인 상, 불순물 후보, 설명되지 않는 강한 peak를 "
                "한 화면에서 읽기 쉽게 정리해주는 XRD 분석기"
            ),
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI", 10),
        ).grid(row=1, column=0, sticky="w", pady=(6, 0))

        content = tk.Frame(self.root, bg=COLORS["bg"])
        content.grid(row=1, column=0, sticky="nsew", padx=18, pady=(0, 18))
        content.columnconfigure(1, weight=1)
        content.rowconfigure(0, weight=1)

        sidebar = tk.Frame(
            content,
            width=360,
            bg=COLORS["surface"],
            highlightthickness=1,
            highlightbackground=COLORS["border"],
            padx=16,
            pady=16,
        )
        sidebar.grid(row=0, column=0, sticky="nsw", padx=(0, 14))
        sidebar.grid_propagate(False)
        sidebar.columnconfigure(0, weight=1)

        main = tk.Frame(content, bg=COLORS["bg"])
        main.grid(row=0, column=1, sticky="nsew")
        main.columnconfigure(0, weight=1)
        main.rowconfigure(1, weight=1)

        self._build_sidebar(sidebar)
        self._build_main_panel(main)

    def _build_sidebar(self, parent: tk.Frame) -> None:
        section = self._section(parent, "1. Files", "분석할 TXT와 reference 위치를 선택합니다.")
        section.grid(row=0, column=0, sticky="ew")
        section.columnconfigure(0, weight=1)

        self._labeled_entry(
            section,
            row=0,
            label="Input TXT",
            variable=self.input_path_var,
            browse_command=self._choose_input_file,
        )
        self._labeled_entry(
            section,
            row=1,
            label="Reference JSON / Folder",
            variable=self.reference_path_var,
            browse_command=self._choose_reference_file,
            extra_button=("Folder", self._choose_reference_folder),
        )

        reference_hint = tk.Frame(section, bg=COLORS["surface"])
        reference_hint.grid(row=2, column=0, sticky="ew", pady=(8, 0))
        reference_hint.columnconfigure(0, weight=1)
        tk.Label(
            reference_hint,
            text="기본값은 앱 안의 data 폴더 전체입니다.",
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI", 9),
        ).grid(row=0, column=0, sticky="w")
        ttk.Button(
            reference_hint,
            text="Use Built-in Data",
            style="Secondary.TButton",
            command=self._use_default_reference_folder,
        ).grid(row=1, column=0, sticky="w", pady=(8, 0))

        preset_section = self._section(
            parent,
            "2. Quick Presets",
            "너무 많은 peak가 잡히거나 너무 민감할 때 빠르게 바꿉니다.",
        )
        preset_section.grid(row=1, column=0, sticky="ew", pady=(14, 0))
        ttk.Button(
            preset_section,
            text="Balanced",
            style="Secondary.TButton",
            command=self._apply_balanced_preset,
        ).grid(row=0, column=0, sticky="ew")
        ttk.Button(
            preset_section,
            text="Strict",
            style="Secondary.TButton",
            command=self._apply_strict_preset,
        ).grid(row=1, column=0, sticky="ew", pady=(8, 0))
        ttk.Button(
            preset_section,
            text="Sensitive",
            style="Secondary.TButton",
            command=self._apply_sensitive_preset,
        ).grid(row=2, column=0, sticky="ew", pady=(8, 0))

        options = self._section(parent, "3. Analysis Options", "필요할 때만 조정하면 됩니다.")
        options.grid(row=2, column=0, sticky="ew", pady=(14, 0))
        options.columnconfigure(1, weight=1)
        options.columnconfigure(3, weight=1)

        self._option_row(options, 0, "Kind", self.kind_var, widget="combo", values=("auto", "profile", "peak-list"))
        self._option_row(options, 0, "Wavelength (A)", self.wavelength_var, column=2)
        self._option_row(options, 1, "Min rel. intensity", self.min_intensity_var)
        self._option_row(options, 1, "Min prominence", self.min_prominence_var, column=2)
        self._option_row(options, 2, "Min separation", self.min_separation_var)
        self._option_row(options, 2, "Tolerance", self.tolerance_var, column=2)
        self._option_row(options, 3, "Top phases", self.top_phases_var)
        self._option_row(options, 3, "Max matching peaks", self.max_peaks_var, column=2)

        actions = self._section(parent, "4. Actions", "분석과 저장을 한 곳에서 처리합니다.")
        actions.grid(row=3, column=0, sticky="ew", pady=(14, 0))
        actions.columnconfigure(0, weight=1)
        ttk.Button(actions, text="Analyze", style="Accent.TButton", command=self.run_analysis).grid(
            row=0, column=0, sticky="ew"
        )
        ttk.Button(actions, text="Save TXT Report", style="Secondary.TButton", command=self.save_text_report).grid(
            row=1, column=0, sticky="ew", pady=(8, 0)
        )
        ttk.Button(actions, text="Save JSON Report", style="Secondary.TButton", command=self.save_json_report).grid(
            row=2, column=0, sticky="ew", pady=(8, 0)
        )
        ttk.Button(actions, text="Open App Folder", style="Secondary.TButton", command=self.open_app_folder).grid(
            row=3, column=0, sticky="ew", pady=(8, 0)
        )

        status_box = tk.Frame(
            parent,
            bg=COLORS["surface_alt"],
            highlightthickness=1,
            highlightbackground=COLORS["border"],
            padx=12,
            pady=12,
        )
        status_box.grid(row=4, column=0, sticky="sew", pady=(16, 0))
        parent.rowconfigure(4, weight=1)

        tk.Label(
            status_box,
            text="Status",
            bg=COLORS["surface_alt"],
            fg=COLORS["muted"],
            font=("Segoe UI Semibold", 10),
        ).pack(anchor="w")
        tk.Label(
            status_box,
            textvariable=self.status_var,
            bg=COLORS["surface_alt"],
            fg=COLORS["text"],
            font=("Segoe UI", 10),
            justify="left",
            wraplength=300,
        ).pack(anchor="w", pady=(8, 0))

    def _build_main_panel(self, parent: tk.Frame) -> None:
        card_row = tk.Frame(parent, bg=COLORS["bg"])
        card_row.grid(row=0, column=0, sticky="ew", pady=(0, 14))
        for column in range(4):
            card_row.columnconfigure(column, weight=1)

        self.summary_cards["primary"] = SummaryCard(card_row, "Primary Phase")
        self.summary_cards["primary"].grid(row=0, column=0, sticky="nsew", padx=(0, 10))
        self.summary_cards["confidence"] = SummaryCard(card_row, "Confidence")
        self.summary_cards["confidence"].grid(row=0, column=1, sticky="nsew", padx=(0, 10))
        self.summary_cards["peaks"] = SummaryCard(card_row, "Peaks Used")
        self.summary_cards["peaks"].grid(row=0, column=2, sticky="nsew", padx=(0, 10))
        self.summary_cards["flags"] = SummaryCard(card_row, "Readout")
        self.summary_cards["flags"].grid(row=0, column=3, sticky="nsew")

        notebook = ttk.Notebook(parent)
        notebook.grid(row=1, column=0, sticky="nsew")

        dashboard_tab = ttk.Frame(notebook, style="Surface.TFrame")
        visualization_tab = ttk.Frame(notebook, style="Surface.TFrame")
        report_tab = ttk.Frame(notebook, style="Surface.TFrame")
        notebook.add(dashboard_tab, text="Dashboard")
        notebook.add(visualization_tab, text="Visualization")
        notebook.add(report_tab, text="Report")

        self._build_dashboard_tab(dashboard_tab)
        self._build_visualization_tab(visualization_tab)
        self._build_report_tab(report_tab)

    def _build_dashboard_tab(self, parent: ttk.Frame) -> None:
        parent.columnconfigure(0, weight=1)
        parent.columnconfigure(1, weight=1)
        parent.rowconfigure(0, weight=1)
        parent.rowconfigure(1, weight=1)

        candidate_panel = self._panel(parent, "Top Candidate Phases", "점수가 높은 상 후보를 비교합니다.")
        candidate_panel.grid(row=0, column=0, sticky="nsew", padx=(0, 10), pady=(0, 10))
        self.candidate_tree = self._build_tree(
            candidate_panel,
            columns=("phase", "formula", "score", "support"),
            headings={
                "phase": "Phase",
                "formula": "Formula",
                "score": "Score",
                "support": "Support",
            },
            widths={"phase": 210, "formula": 90, "score": 80, "support": 80},
        )

        primary_panel = self._panel(parent, "Primary Interpretation", "메인 상이 왜 이렇게 판단됐는지 읽기 쉽게 요약합니다.")
        primary_panel.grid(row=0, column=1, sticky="nsew", pady=(0, 10))
        self.primary_text = self._readonly_text(primary_panel)

        peak_panel = self._panel(
            parent,
            "Observed Peaks and Phase Hints",
            "실제로 잡힌 주요 peak와 그 peak를 설명하는 phase 후보를 같이 보여줍니다.",
        )
        peak_panel.grid(row=1, column=0, sticky="nsew", padx=(0, 10))
        self.peak_tree = self._build_tree(
            peak_panel,
            columns=("two_theta", "rel_i", "d_spacing", "role", "note"),
            headings={
                "two_theta": "2theta",
                "rel_i": "Rel.I",
                "d_spacing": "d (A)",
                "role": "Role",
                "note": "Phase hints",
            },
            widths={"two_theta": 70, "rel_i": 70, "d_spacing": 90, "role": 90, "note": 250},
        )

        secondary_panel = self._panel(parent, "Impurities, Warnings, Next Steps", "불순물 후보와 남는 peak를 묶어서 보여줍니다.")
        secondary_panel.grid(row=1, column=1, sticky="nsew")
        self.secondary_text = self._readonly_text(secondary_panel)

    def _build_visualization_tab(self, parent: ttk.Frame) -> None:
        parent.columnconfigure(0, weight=1)
        parent.rowconfigure(0, weight=3)
        parent.rowconfigure(1, weight=1)

        pattern_panel = self._panel(
            parent,
            "Diffraction Pattern",
            "관측된 peak 위치만 마커로 찍고, 그 지점을 설명하는 phase 힌트를 함께 보여줍니다.",
        )
        pattern_panel.grid(row=0, column=0, sticky="nsew", pady=(0, 10))
        pattern_panel.rowconfigure(2, weight=1)
        pattern_panel.columnconfigure(0, weight=1)
        self.pattern_canvas = tk.Canvas(
            pattern_panel,
            bg=COLORS["surface"],
            highlightthickness=0,
        )
        self.pattern_canvas.grid(row=2, column=0, sticky="nsew")

        score_panel = self._panel(parent, "Candidate Score View", "상위 후보들의 상대 점수를 막대로 보여줍니다.")
        score_panel.grid(row=1, column=0, sticky="nsew")
        score_panel.rowconfigure(2, weight=1)
        score_panel.columnconfigure(0, weight=1)
        self.score_canvas = tk.Canvas(
            score_panel,
            bg=COLORS["surface"],
            highlightthickness=0,
            height=180,
        )
        self.score_canvas.grid(row=2, column=0, sticky="nsew")

        self.pattern_canvas.bind("<Configure>", lambda _event: self._schedule_visual_refresh())
        self.score_canvas.bind("<Configure>", lambda _event: self._schedule_visual_refresh())

    def _build_report_tab(self, parent: ttk.Frame) -> None:
        parent.columnconfigure(0, weight=1)
        parent.rowconfigure(0, weight=1)
        panel = self._panel(parent, "Full Text Report", "저장되는 리포트와 같은 텍스트를 그대로 확인합니다.")
        panel.grid(row=0, column=0, sticky="nsew")
        panel.rowconfigure(2, weight=1)
        panel.columnconfigure(0, weight=1)

        self.report_text = tk.Text(
            panel,
            wrap="word",
            font=("Consolas", 10),
            bg=COLORS["surface"],
            fg=COLORS["text"],
            relief="flat",
            padx=8,
            pady=8,
        )
        self.report_text.grid(row=2, column=0, sticky="nsew")
        scrollbar = ttk.Scrollbar(panel, orient="vertical", command=self.report_text.yview)
        scrollbar.grid(row=2, column=1, sticky="ns")
        self.report_text.configure(yscrollcommand=scrollbar.set)

    def _section(self, parent: tk.Widget, title: str, subtitle: str) -> tk.Frame:
        frame = tk.Frame(parent, bg=COLORS["surface"])
        frame.columnconfigure(0, weight=1)
        tk.Label(
            frame,
            text=title,
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Segoe UI Semibold", 12),
        ).grid(row=0, column=0, sticky="w")
        tk.Label(
            frame,
            text=subtitle,
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI", 9),
            wraplength=300,
            justify="left",
        ).grid(row=1, column=0, sticky="w", pady=(4, 10))
        return frame

    def _panel(self, parent: tk.Widget, title: str, subtitle: str) -> tk.Frame:
        frame = tk.Frame(
            parent,
            bg=COLORS["surface"],
            highlightthickness=1,
            highlightbackground=COLORS["border"],
            padx=14,
            pady=14,
        )
        frame.columnconfigure(0, weight=1)
        frame.rowconfigure(2, weight=1)
        tk.Label(
            frame,
            text=title,
            bg=COLORS["surface"],
            fg=COLORS["text"],
            font=("Segoe UI Semibold", 12),
        ).grid(row=0, column=0, sticky="w")
        tk.Label(
            frame,
            text=subtitle,
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI", 9),
        ).grid(row=1, column=0, sticky="w", pady=(4, 10))
        return frame

    def _readonly_text(self, parent: tk.Widget) -> tk.Text:
        text = tk.Text(
            parent,
            wrap="word",
            font=("Segoe UI", 10),
            bg=COLORS["surface"],
            fg=COLORS["text"],
            relief="flat",
            padx=4,
            pady=4,
        )
        text.grid(row=2, column=0, sticky="nsew")
        scrollbar = ttk.Scrollbar(parent, orient="vertical", command=text.yview)
        scrollbar.grid(row=2, column=1, sticky="ns")
        text.configure(yscrollcommand=scrollbar.set, state="disabled")
        return text

    def _build_tree(
        self,
        parent: tk.Widget,
        columns: tuple[str, ...],
        headings: dict[str, str],
        widths: dict[str, int],
    ) -> ttk.Treeview:
        parent.rowconfigure(2, weight=1)
        parent.columnconfigure(0, weight=1)
        tree = ttk.Treeview(parent, columns=columns, show="headings")
        tree.grid(row=2, column=0, sticky="nsew")
        scrollbar = ttk.Scrollbar(parent, orient="vertical", command=tree.yview)
        scrollbar.grid(row=2, column=1, sticky="ns")
        tree.configure(yscrollcommand=scrollbar.set)

        for column in columns:
            tree.heading(column, text=headings[column])
            anchor = "center" if column not in {"phase", "note"} else "w"
            tree.column(column, width=widths[column], anchor=anchor, stretch=column in {"phase", "note"})
        return tree

    def _labeled_entry(
        self,
        parent: tk.Widget,
        row: int,
        label: str,
        variable: tk.StringVar,
        browse_command: callable,
        extra_button: tuple[str, callable] | None = None,
    ) -> None:
        tk.Label(
            parent,
            text=label,
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI Semibold", 9),
        ).grid(row=row * 2 + 2, column=0, sticky="w")

        entry_row = tk.Frame(parent, bg=COLORS["surface"])
        entry_row.grid(row=row * 2 + 3, column=0, sticky="ew", pady=(6, 0))
        entry_row.columnconfigure(0, weight=1)
        ttk.Entry(entry_row, textvariable=variable).grid(row=0, column=0, sticky="ew")
        ttk.Button(entry_row, text="Browse", style="Secondary.TButton", command=browse_command).grid(
            row=0, column=1, padx=(8, 0)
        )
        if extra_button is not None:
            ttk.Button(
                entry_row,
                text=extra_button[0],
                style="Secondary.TButton",
                command=extra_button[1],
            ).grid(row=0, column=2, padx=(8, 0))

    def _option_row(
        self,
        parent: tk.Widget,
        row: int,
        label: str,
        variable: tk.StringVar,
        column: int = 0,
        widget: str = "entry",
        values: tuple[str, ...] = (),
    ) -> None:
        tk.Label(
            parent,
            text=label,
            bg=COLORS["surface"],
            fg=COLORS["muted"],
            font=("Segoe UI Semibold", 9),
        ).grid(row=row, column=column, sticky="w", pady=4, padx=(0, 8))

        if widget == "combo":
            control = ttk.Combobox(parent, textvariable=variable, values=values, state="readonly")
        else:
            control = ttk.Entry(parent, textvariable=variable)
        control.grid(row=row, column=column + 1, sticky="ew", pady=4, padx=(0, 14))

    def _choose_input_file(self) -> None:
        selected = filedialog.askopenfilename(
            title="Select XRD TXT file",
            filetypes=[("Text files", "*.txt"), ("All files", "*.*")],
        )
        if selected:
            self.input_path_var.set(selected)

    def _choose_reference_file(self) -> None:
        selected = filedialog.askopenfilename(
            title="Select reference JSON file",
            filetypes=[("JSON files", "*.json"), ("All files", "*.*")],
        )
        if selected:
            self.reference_path_var.set(selected)

    def _choose_reference_folder(self) -> None:
        selected = filedialog.askdirectory(title="Select reference folder")
        if selected:
            self.reference_path_var.set(selected)

    def _use_default_reference_folder(self) -> None:
        self.reference_path_var.set(str(default_reference_path()))
        self.status_var.set("Reference를 앱의 기본 data 폴더로 맞췄습니다.")

    def _apply_balanced_preset(self) -> None:
        self.min_intensity_var.set("5.0")
        self.min_prominence_var.set("3.0")
        self.min_separation_var.set("0.25")
        self.tolerance_var.set("0.25")
        self.max_peaks_var.set("30")
        self.top_phases_var.set("5")
        self.status_var.set("Balanced preset을 적용했습니다.")

    def _apply_strict_preset(self) -> None:
        self.min_intensity_var.set("8.0")
        self.min_prominence_var.set("4.5")
        self.min_separation_var.set("0.30")
        self.tolerance_var.set("0.20")
        self.max_peaks_var.set("22")
        self.top_phases_var.set("5")
        self.status_var.set("Strict preset을 적용했습니다. noisy 데이터에서 더 보수적으로 봅니다.")

    def _apply_sensitive_preset(self) -> None:
        self.min_intensity_var.set("3.0")
        self.min_prominence_var.set("2.0")
        self.min_separation_var.set("0.20")
        self.tolerance_var.set("0.30")
        self.max_peaks_var.set("36")
        self.top_phases_var.set("6")
        self.status_var.set("Sensitive preset을 적용했습니다. 약한 peak도 더 많이 봅니다.")

    def _collect_args(self) -> dict[str, object]:
        input_path = Path(self.input_path_var.get().strip())
        reference_path = Path(self.reference_path_var.get().strip())

        if not input_path.exists():
            raise ValueError("먼저 분석할 TXT 파일을 골라 주세요.")
        if not reference_path.exists():
            raise ValueError("Reference JSON 또는 폴더를 찾지 못했습니다.")

        return {
            "input_path": input_path,
            "reference_path": reference_path,
            "input_kind": self.kind_var.get().strip(),
            "wavelength": float(self.wavelength_var.get().strip()),
            "min_relative_intensity": float(self.min_intensity_var.get().strip()),
            "min_prominence": float(self.min_prominence_var.get().strip()),
            "min_separation": float(self.min_separation_var.get().strip()),
            "tolerance": float(self.tolerance_var.get().strip()),
            "top_phase_count": int(self.top_phases_var.get().strip()),
            "max_peak_count": int(self.max_peaks_var.get().strip()),
        }

    def run_analysis(self) -> None:
        try:
            args = self._collect_args()
        except Exception as exc:
            self.status_var.set(f"설정 확인 필요: {exc}")
            messagebox.showerror("Invalid Input", str(exc))
            return

        self.status_var.set("분석 중입니다...")
        self.root.update_idletasks()

        try:
            report = run_analysis(**args)
        except Exception as exc:
            self.status_var.set(f"분석 실패: {exc}")
            messagebox.showerror("Analysis Failed", str(exc))
            return

        self.last_report = report
        self.last_report_text = format_report(report)
        self._populate_results(report)
        primary_name = report.phase_matches[0].phase.name if report.phase_matches else "No match"
        self.status_var.set(f"분석 완료. 메인 후보는 {primary_name} 입니다.")

    def _populate_results(self, report: AnalysisReport) -> None:
        self._update_summary_cards(report)
        self._update_candidate_tree(report)
        self._update_peak_tree(report)
        self._set_text_widget(self.primary_text, self._build_primary_summary(report))
        self._set_text_widget(self.secondary_text, self._build_secondary_summary(report))
        self._set_text_widget(self.report_text, self.last_report_text)
        self._schedule_visual_refresh()

    def _clear_results(self) -> None:
        self.summary_cards["primary"].set("-", "분석 전")
        self.summary_cards["confidence"].set("-", "점수와 coverage가 여기에 표시됩니다.")
        self.summary_cards["peaks"].set("-", "주요 peak 수가 여기에 표시됩니다.")
        self.summary_cards["flags"].set("Ready", "아직 분석 결과가 없습니다.", COLORS["accent"])

        for tree in (self.candidate_tree, self.peak_tree):
            for item in tree.get_children():
                tree.delete(item)

        self._set_text_widget(
            self.primary_text,
            "Analyze를 누르면 메인 상에 대한 요약 설명이 여기에 표시됩니다.",
        )
        self._set_text_widget(
            self.secondary_text,
            "불순물 후보, 경고, 설명되지 않는 peak가 여기에 정리됩니다.",
        )
        self._set_text_widget(
            self.report_text,
            "텍스트 리포트는 분석 후 이 탭에서 바로 검토할 수 있습니다.",
        )
        self._draw_empty_plot(self.pattern_canvas, "분석 후 measured pattern과 reference overlay가 여기에 그려집니다.")
        self._draw_empty_plot(self.score_canvas, "상위 후보들의 score 막대 그래프가 여기에 표시됩니다.")

    def _update_summary_cards(self, report: AnalysisReport) -> None:
        primary = report.phase_matches[0] if report.phase_matches else None
        if primary is None:
            self.summary_cards["primary"].set(
                "No match",
                "현재 reference 안에서 뚜렷한 상 후보를 찾지 못했습니다.",
                COLORS["danger"],
            )
            self.summary_cards["confidence"].set("Low", "score와 support가 모두 낮습니다.", COLORS["danger"])
        else:
            formula = primary.phase.formula or "-"
            category = primary.phase.category or "uncategorized"
            self.summary_cards["primary"].set(primary.phase.name, f"{formula} • {category}", COLORS["text"])
            confidence_label, confidence_color = self._confidence_readout(primary)
            self.summary_cards["confidence"].set(
                confidence_label,
                f"score {primary.score:.2f} • coverage {primary.coverage:.2f} • support {primary.observed_support:.2f}",
                confidence_color,
            )

        self.summary_cards["peaks"].set(
            f"{len(report.matching_peaks)} / {len(report.detected_peaks)}",
            "matching에 사용된 주요 peak / 전체 검출 peak",
            COLORS["accent"],
        )

        warning_count = len(report.metadata.get("warnings") or [])
        impurity_count = len(report.impurity_phase_matches)
        unexplained_count = len(report.unexplained_peaks)
        if primary and primary.score >= 0.75 and impurity_count == 0 and unexplained_count <= 1:
            readout = "Clean"
            color = COLORS["success"]
        elif primary and primary.score >= 0.5:
            readout = "Review"
            color = COLORS["warning"]
        else:
            readout = "Uncertain"
            color = COLORS["danger"]
        self.summary_cards["flags"].set(
            readout,
            f"{impurity_count} impurity hints • {unexplained_count} unexplained peaks • {warning_count} warnings",
            color,
        )

    def _confidence_readout(self, phase_match: PhaseMatch) -> tuple[str, str]:
        score = phase_match.score
        support = phase_match.observed_support
        if score >= 0.8 and support >= 0.6:
            return "High", COLORS["success"]
        if score >= 0.55 and support >= 0.25:
            return "Medium", COLORS["warning"]
        return "Low", COLORS["danger"]

    def _peak_key(self, two_theta: float) -> float:
        return round(two_theta, 3)

    def _primary_alignment_map(self, report: AnalysisReport) -> dict[float, object]:
        primary = report.phase_matches[0] if report.phase_matches else None
        if primary is None:
            return {}
        return {
            self._peak_key(alignment.observed_two_theta): alignment
            for alignment in primary.matched_peaks
        }

    def _impurity_alignment_map(self, report: AnalysisReport) -> dict[float, list[object]]:
        primary_keys = set(self._primary_alignment_map(report))
        impurity_map: dict[float, list[object]] = {}
        for phase_match in report.impurity_phase_matches:
            for alignment in phase_match.matched_peaks:
                key = self._peak_key(alignment.observed_two_theta)
                if key in primary_keys:
                    continue
                impurity_map.setdefault(key, []).append(alignment)
        return impurity_map

    def _peak_interpretation_lookup(self, report: AnalysisReport) -> dict[float, object]:
        return {
            self._peak_key(interpretation.observed_peak.two_theta): interpretation
            for interpretation in report.peak_interpretations
        }

    def _phase_short_name(self, phase_name: str) -> str:
        return phase_name.split("-", maxsplit=1)[0].strip()

    def _format_phase_hints(self, report: AnalysisReport, peak: object, limit: int = 3) -> str:
        interpretation = self._peak_interpretation_lookup(report).get(self._peak_key(peak.two_theta))
        if interpretation is None or not interpretation.candidate_matches:
            return "No library assignment"

        primary_phase_name = report.phase_matches[0].phase.name if report.phase_matches else None
        hints: list[str] = []
        seen: set[tuple[str, str]] = set()
        for alignment in interpretation.candidate_matches:
            dedupe_key = (alignment.phase_id, alignment.hkl or "")
            if dedupe_key in seen:
                continue
            seen.add(dedupe_key)

            phase_label = self._phase_short_name(alignment.phase_name)
            if alignment.phase_name == primary_phase_name and alignment.hkl:
                hint = f"{phase_label} ({alignment.hkl})"
            elif alignment.hkl:
                hint = f"{phase_label} ({alignment.hkl})"
            else:
                hint = phase_label

            hints.append(hint)
            if len(hints) >= limit:
                break

        return "; ".join(hints) if hints else "No library assignment"

    def _peak_role(
        self,
        peak: object,
        primary_alignments: dict[float, object],
        impurity_alignments: dict[float, list[object]],
        unexplained_keys: set[float],
    ) -> str:
        key = self._peak_key(peak.two_theta)
        if key in primary_alignments:
            return "Primary"
        if key in impurity_alignments:
            return "Impurity"
        if key in unexplained_keys:
            return "Unexplained"
        return "Candidate"

    def _update_candidate_tree(self, report: AnalysisReport) -> None:
        for item in self.candidate_tree.get_children():
            self.candidate_tree.delete(item)

        for phase_match in report.phase_matches:
            self.candidate_tree.insert(
                "",
                "end",
                values=(
                    phase_match.phase.name,
                    phase_match.phase.formula or "-",
                    f"{phase_match.score:.3f}",
                    f"{phase_match.observed_support:.3f}",
                ),
            )

    def _update_peak_tree(self, report: AnalysisReport) -> None:
        for item in self.peak_tree.get_children():
            self.peak_tree.delete(item)

        primary_alignments = self._primary_alignment_map(report)
        impurity_alignments = self._impurity_alignment_map(report)
        unexplained_keys = {
            self._peak_key(peak.two_theta)
            for peak in report.unexplained_peaks
        }

        for peak in report.matching_peaks:
            role = self._peak_role(
                peak=peak,
                primary_alignments=primary_alignments,
                impurity_alignments=impurity_alignments,
                unexplained_keys=unexplained_keys,
            )
            note = self._format_phase_hints(report, peak)
            self.peak_tree.insert(
                "",
                "end",
                values=(
                    f"{peak.two_theta:.2f}",
                    f"{peak.relative_intensity:.1f}",
                    f"{peak.d_spacing:.4f}",
                    role,
                    note,
                ),
            )

    def _build_primary_summary(self, report: AnalysisReport) -> str:
        if not report.phase_matches:
            return "현재 reference 안에서 뚜렷한 상 후보를 찾지 못했습니다."

        primary = report.phase_matches[0]
        lines = [
            f"Best match: {primary.phase.name} [{primary.phase.formula or '-'}]",
            "",
            (
                f"이 후보는 score {primary.score:.3f}, coverage {primary.coverage:.3f}, "
                f"observed support {primary.observed_support:.3f}를 보였습니다."
            ),
            (
                f"주요 matching peak {len(report.matching_peaks)}개 중 "
                f"{len(primary.matched_peaks)}개가 이 상과 직접 정렬됩니다."
            ),
        ]
        if primary.phase.notes:
            lines.extend(["", f"Note: {primary.phase.notes}"])

        if primary.matched_peaks:
            lines.extend(["", "Matched reflections:"])
            for alignment in primary.matched_peaks[:8]:
                hkl_text = f" ({alignment.hkl})" if alignment.hkl else ""
                meaning = alignment.meaning or "supporting reflection"
                lines.append(
                    f"- {alignment.observed_two_theta:.2f} deg -> {alignment.reference_two_theta:.2f}{hkl_text}"
                    f" | delta {alignment.delta_two_theta:.3f} | {meaning}"
                )
        else:
            lines.extend(["", "이 후보와 직접 맞은 peak가 아직 충분하지 않습니다."])

        return "\n".join(lines)

    def _build_secondary_summary(self, report: AnalysisReport) -> str:
        lines: list[str] = []
        warnings = report.metadata.get("warnings") or []
        if warnings:
            lines.append("Warnings:")
            for warning in warnings:
                lines.append(f"- {warning}")
            lines.append("")

        lines.append("Possible impurities:")
        if report.impurity_phase_matches:
            primary_positions = []
            if report.phase_matches:
                primary_positions = [
                    alignment.observed_two_theta
                    for alignment in report.phase_matches[0].matched_peaks
                ]
            for phase_match in report.impurity_phase_matches:
                unique_positions = [
                    alignment.observed_two_theta
                    for alignment in phase_match.matched_peaks
                    if all(abs(alignment.observed_two_theta - value) > 0.25 for value in primary_positions)
                ]
                if unique_positions:
                    position_text = ", ".join(f"{value:.2f}" for value in unique_positions[:4])
                else:
                    position_text = "메인 상과 겹치는 peak가 많음"
                lines.append(
                    f"- {phase_match.phase.name} [{phase_match.phase.formula or '-'}] "
                    f"| score {phase_match.score:.3f} | unique peaks: {position_text}"
                )
        else:
            lines.append("- 뚜렷한 2차상 후보를 분리하지 못했습니다.")

        lines.append("")
        lines.append("Unexplained strong peaks:")
        if report.unexplained_peaks:
            for peak in report.unexplained_peaks[:8]:
                lines.append(
                    f"- {peak.two_theta:.2f} deg | rel.I {peak.relative_intensity:.1f} | d {peak.d_spacing:.4f} A"
                )
        else:
            lines.append("- 주요 matching peak 안에서는 남는 강한 peak가 없습니다.")

        lines.append("")
        lines.append("Recommended next step:")
        if report.unexplained_peaks:
            lines.append("- unexplained peak를 중심으로 reference를 더 늘리거나 tolerance를 다시 확인해 보세요.")
        elif report.impurity_phase_matches:
            lines.append("- 메인 상은 잡혔고, impurity 후보의 unique peak 위주로 추가 확인하면 됩니다.")
        else:
            lines.append("- 현재 결과는 비교적 깔끔합니다. 필요하면 stricter preset으로 다시 한 번 확인해 보세요.")

        return "\n".join(lines)

    def _set_text_widget(self, widget: tk.Text, text: str) -> None:
        widget.configure(state="normal")
        widget.delete("1.0", tk.END)
        widget.insert("1.0", text)
        widget.configure(state="disabled")

    def _schedule_visual_refresh(self) -> None:
        if self._visual_redraw_job is not None:
            self.root.after_cancel(self._visual_redraw_job)
        self._visual_redraw_job = self.root.after(60, self._redraw_visualizations)

    def _redraw_visualizations(self) -> None:
        self._visual_redraw_job = None
        if self.last_report is None:
            self._draw_empty_plot(self.pattern_canvas, "분석 후 measured pattern과 reference overlay가 여기에 그려집니다.")
            self._draw_empty_plot(self.score_canvas, "상위 후보들의 score 막대 그래프가 여기에 표시됩니다.")
            return
        self._draw_pattern_plot(self.last_report)
        self._draw_score_plot(self.last_report)

    def _draw_empty_plot(self, canvas: tk.Canvas, message: str) -> None:
        width = max(canvas.winfo_width(), 200)
        height = max(canvas.winfo_height(), 120)
        canvas.delete("all")
        canvas.create_rectangle(0, 0, width, height, fill=COLORS["surface"], outline="")
        canvas.create_text(
            width / 2,
            height / 2,
            text=message,
            fill=COLORS["muted"],
            font=("Segoe UI", 11),
            width=width - 40,
        )

    def _draw_pattern_plot(self, report: AnalysisReport) -> None:
        canvas = self.pattern_canvas
        width = max(canvas.winfo_width(), 300)
        height = max(canvas.winfo_height(), 240)
        canvas.delete("all")
        canvas.create_rectangle(0, 0, width, height, fill=COLORS["surface"], outline="")

        left = 70
        right = width - 28
        top = 52
        bottom = height - 42
        main_bottom = bottom - 22

        positions = [peak.two_theta for peak in report.detected_peaks] or [10.0, 80.0]
        if report.raw_profile_points:
            positions.extend(point[0] for point in report.raw_profile_points)
        x_min = min(positions)
        x_max = max(positions)
        if x_max - x_min < 2.0:
            x_min -= 1.0
            x_max += 1.0
        pad = max((x_max - x_min) * 0.03, 0.5)
        x_min -= pad
        x_max += pad

        def x_to_canvas(value: float) -> float:
            return left + (value - x_min) / (x_max - x_min) * (right - left)

        def main_y(value: float) -> float:
            return main_bottom - value * (main_bottom - top)

        step = self._nice_tick_step(x_max - x_min)
        tick = math.floor(x_min / step) * step
        while tick <= x_max + step:
            x = x_to_canvas(tick)
            canvas.create_line(x, top, x, main_bottom, fill=COLORS["chart_grid"])
            canvas.create_text(
                x,
                bottom - 2,
                text=f"{tick:.0f}",
                fill=COLORS["muted"],
                font=("Segoe UI", 9),
                anchor="n",
            )
            tick += step

        for fraction in (0.25, 0.5, 0.75, 1.0):
            y = main_y(fraction)
            canvas.create_line(left, y, right, y, fill=COLORS["chart_grid"])
            canvas.create_text(
                left - 10,
                y,
                text=f"{int(fraction * 100)}",
                fill=COLORS["muted"],
                font=("Segoe UI", 9),
                anchor="e",
            )

        canvas.create_line(left, top, left, main_bottom, fill=COLORS["border"], width=1)
        canvas.create_line(left, main_bottom, right, main_bottom, fill=COLORS["border"], width=1)
        canvas.create_text(left, 12, text="Intensity", anchor="w", fill=COLORS["muted"], font=("Segoe UI", 9))
        canvas.create_text(right, bottom + 4, text="2theta", anchor="e", fill=COLORS["muted"], font=("Segoe UI", 9))
        canvas.create_text(
            left,
            30,
            text="Markers are anchored to observed peaks only. Blue = primary, orange = secondary, red = unexplained.",
            anchor="w",
            fill=COLORS["muted"],
            font=("Segoe UI", 8),
        )

        profile_max_intensity = 1.0
        if report.raw_profile_points:
            sampled_points = self._sample_points(report.raw_profile_points, max_points=1400)
            profile_max_intensity = max(point[1] for point in report.raw_profile_points) or 1.0
            coords: list[float] = []
            for two_theta, intensity in sampled_points:
                coords.extend([x_to_canvas(two_theta), main_y(intensity / profile_max_intensity)])
            if len(coords) >= 4:
                canvas.create_line(coords, fill=COLORS["chart_line"], width=2.0, smooth=False)

        for peak in report.detected_peaks:
            x = x_to_canvas(peak.two_theta)
            y = main_y(min(peak.relative_intensity / 100.0, 1.0))
            canvas.create_line(x, main_bottom, x, y, fill="#cfd8e6", width=1)

        for peak in report.matching_peaks:
            x = x_to_canvas(peak.two_theta)
            y = main_y(min(peak.relative_intensity / 100.0, 1.0))
            canvas.create_line(x, main_bottom, x, y, fill=COLORS["chart_peak"], width=2)

        primary_alignments = self._primary_alignment_map(report)
        impurity_alignments = self._impurity_alignment_map(report)
        unexplained_keys = {
            self._peak_key(peak.two_theta)
            for peak in report.unexplained_peaks
        }

        label_x_positions: list[float] = []

        def try_label(two_theta: float, relative_intensity: float, text: str, color: str) -> None:
            x = x_to_canvas(two_theta)
            if any(abs(x - used_x) < 58 for used_x in label_x_positions):
                return
            label_y = max(top + 20, main_y(min(relative_intensity / 100.0, 1.0)) - 14)
            canvas.create_text(
                x,
                label_y,
                text=text,
                fill=color,
                font=("Segoe UI Semibold", 8),
                anchor="s",
                width=90,
            )
            label_x_positions.append(x)

        for peak in report.matching_peaks:
            key = self._peak_key(peak.two_theta)
            x = x_to_canvas(peak.two_theta)
            y = main_y(min(peak.relative_intensity / 100.0, 1.0))

            if key in primary_alignments:
                canvas.create_oval(
                    x - 4,
                    y - 4,
                    x + 4,
                    y + 4,
                    fill=COLORS["chart_primary"],
                    outline="",
                )
            elif key in impurity_alignments:
                canvas.create_polygon(
                    x,
                    y - 5,
                    x + 5,
                    y,
                    x,
                    y + 5,
                    x - 5,
                    y,
                    fill=COLORS["chart_impurity_a"],
                    outline="",
                )
            elif key in unexplained_keys:
                canvas.create_oval(
                    x - 5,
                    y - 5,
                    x + 5,
                    y + 5,
                    outline=COLORS["chart_impurity_b"],
                    width=2,
                )
            else:
                canvas.create_oval(
                    x - 3,
                    y - 3,
                    x + 3,
                    y + 3,
                    fill=COLORS["chart_peak"],
                    outline="",
                )

        primary = report.phase_matches[0] if report.phase_matches else None
        if primary is not None:
            canvas.create_text(
                right,
                12,
                text=f"Primary: {primary.phase.name}",
                anchor="e",
                fill=COLORS["chart_primary"],
                font=("Segoe UI Semibold", 9),
            )
            for alignment in sorted(
                primary.matched_peaks,
                key=lambda item: item.observed_relative_intensity,
                reverse=True,
            ):
                label = f"({alignment.hkl})" if alignment.hkl else self._phase_short_name(alignment.phase_name)
                try_label(
                    two_theta=alignment.observed_two_theta,
                    relative_intensity=alignment.observed_relative_intensity,
                    text=label,
                    color=COLORS["chart_primary"],
                )
                if len(label_x_positions) >= 6:
                    break

        impurity_label_count = 0
        for key, alignments in sorted(
            impurity_alignments.items(),
            key=lambda item: max(alignment.observed_relative_intensity for alignment in item[1]),
            reverse=True,
        ):
            best_alignment = max(
                alignments,
                key=lambda alignment: (alignment.confidence, alignment.observed_relative_intensity),
            )
            try_label(
                two_theta=best_alignment.observed_two_theta,
                relative_intensity=best_alignment.observed_relative_intensity,
                text=self._phase_short_name(best_alignment.phase_name),
                color=COLORS["chart_impurity_a"],
            )
            impurity_label_count += 1
            if impurity_label_count >= 4:
                break

        for peak in sorted(
            report.unexplained_peaks,
            key=lambda item: item.relative_intensity,
            reverse=True,
        )[:3]:
            try_label(
                two_theta=peak.two_theta,
                relative_intensity=peak.relative_intensity,
                text="Unassigned",
                color=COLORS["chart_impurity_b"],
            )

        legend_y = bottom - 4
        self._draw_legend_item(canvas, left + 10, legend_y, COLORS["chart_line"], "Measured profile")
        self._draw_legend_item(canvas, left + 170, legend_y, COLORS["chart_peak"], "Major peaks used")
        self._draw_legend_item(canvas, left + 330, legend_y, COLORS["chart_primary"], "Primary-supported peak")
        self._draw_legend_item(canvas, left + 540, legend_y, COLORS["chart_impurity_a"], "Secondary / impurity-supported peak")
        self._draw_legend_item(canvas, left + 860, legend_y, COLORS["chart_impurity_b"], "Unexplained strong peak")

    def _draw_score_plot(self, report: AnalysisReport) -> None:
        canvas = self.score_canvas
        width = max(canvas.winfo_width(), 320)
        height = max(canvas.winfo_height(), 160)
        canvas.delete("all")
        canvas.create_rectangle(0, 0, width, height, fill=COLORS["surface"], outline="")

        if not report.phase_matches:
            self._draw_empty_plot(canvas, "표시할 candidate score가 없습니다.")
            return

        left = 180
        right = width - 34
        top = 26
        bar_height = 20
        gap = 16
        usable = report.phase_matches[:6]

        canvas.create_text(
            18,
            10,
            text="Top candidate scores",
            anchor="w",
            fill=COLORS["muted"],
            font=("Segoe UI Semibold", 10),
        )

        for index, phase_match in enumerate(usable):
            y = top + index * (bar_height + gap)
            canvas.create_text(
                18,
                y + bar_height / 2,
                text=phase_match.phase.name,
                anchor="w",
                fill=COLORS["text"],
                font=("Segoe UI", 10),
                width=150,
            )
            canvas.create_rectangle(left, y, right, y + bar_height, fill=COLORS["surface_alt"], outline="")
            bar_right = left + (right - left) * max(min(phase_match.score, 1.0), 0.0)
            canvas.create_rectangle(left, y, bar_right, y + bar_height, fill=COLORS["accent"], outline="")
            canvas.create_text(
                right + 8,
                y + bar_height / 2,
                text=f"{phase_match.score:.2f}",
                anchor="w",
                fill=COLORS["text"],
                font=("Segoe UI Semibold", 10),
            )
            canvas.create_text(
                left,
                y + bar_height + 3,
                text=f"support {phase_match.observed_support:.2f} • coverage {phase_match.coverage:.2f}",
                anchor="w",
                fill=COLORS["muted"],
                font=("Segoe UI", 8),
            )

    def _draw_legend_item(
        self,
        canvas: tk.Canvas,
        x: float,
        y: float,
        color: str,
        text: str,
    ) -> None:
        canvas.create_line(x, y, x + 20, y, fill=color, width=3)
        canvas.create_text(
            x + 28,
            y,
            text=text,
            anchor="w",
            fill=COLORS["muted"],
            font=("Segoe UI", 9),
        )

    def _sample_points(
        self,
        points: list[tuple[float, float]],
        max_points: int,
    ) -> list[tuple[float, float]]:
        if len(points) <= max_points:
            return points
        step = max(1, math.ceil(len(points) / max_points))
        sampled = points[::step]
        if sampled[-1] != points[-1]:
            sampled.append(points[-1])
        return sampled

    def _nice_tick_step(self, span: float) -> float:
        for step in (2.0, 5.0, 10.0, 20.0):
            if span / step <= 8:
                return step
        return 25.0

    def save_text_report(self) -> None:
        if not self.last_report_text:
            messagebox.showinfo("No Report", "먼저 Analyze를 실행해 주세요.")
            return

        default_name = self._default_output_stem() + "_report.txt"
        save_path = filedialog.asksaveasfilename(
            title="Save TXT report",
            initialdir=str(default_outputs_dir()),
            initialfile=default_name,
            defaultextension=".txt",
            filetypes=[("Text files", "*.txt")],
        )
        if not save_path:
            return

        Path(save_path).write_text(self.last_report_text, encoding="utf-8")
        self.status_var.set(f"TXT report saved: {save_path}")

    def save_json_report(self) -> None:
        if self.last_report is None:
            messagebox.showinfo("No Report", "먼저 Analyze를 실행해 주세요.")
            return

        default_name = self._default_output_stem() + "_report.json"
        save_path = filedialog.asksaveasfilename(
            title="Save JSON report",
            initialdir=str(default_outputs_dir()),
            initialfile=default_name,
            defaultextension=".json",
            filetypes=[("JSON files", "*.json")],
        )
        if not save_path:
            return

        Path(save_path).write_text(
            json.dumps(self.last_report.to_dict(), indent=2),
            encoding="utf-8",
        )
        self.status_var.set(f"JSON report saved: {save_path}")

    def open_app_folder(self) -> None:
        folder = app_base_dir()
        try:
            os.startfile(folder)  # type: ignore[attr-defined]
        except Exception as exc:
            messagebox.showerror("Open Folder Failed", str(exc))

    def _default_output_stem(self) -> str:
        input_text = self.input_path_var.get().strip()
        if not input_text:
            return "xrd_analysis"
        return Path(input_text).stem


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    startup_input = Path(argv[0]).resolve() if argv else None

    root = tk.Tk()
    XRDAnalyzerApp(root=root, startup_input=startup_input)
    root.mainloop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
