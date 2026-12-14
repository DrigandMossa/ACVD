"""Copy-number window: load segments, review the calls, push a suggestion to the designer."""

import tkinter as tk
from tkinter import filedialog, messagebox, ttk
from typing import List, Optional

from ..cnv.advice import basis_text, matching_tumors, recommend
from ..cnv.analysis import analyze_aneuploidy, aneuploidy_level
from ..cnv.report import aneuploidy_report, example_cnv_text, unit_word
from ..cnv.segments import parse_segments
from ..model import AneuploidyResult, Recommendation
from ..parts.genome import BUILDS, GREY_STATES, n_units
from ..parts.species import default_build, species_label
from ..parts.strategies import STRATEGIES
from ..parts.tumors import TUMORS
from ..seqops import count_noun


class AneuploidyWindow:
    """Load a copy-number segment file, review the calls, and send a suggestion to the designer."""

    def __init__(self, app) -> None:
        self.app = app
        self.species = app.species()
        self.result: Optional[AneuploidyResult] = None
        self.recs: List[Recommendation] = []
        top = self.top = tk.Toplevel(app.root)
        top.title("Copy-number analysis (%s)" % species_label(self.species).lower())
        top.geometry("1020x800")
        top.minsize(880, 620)
        defaults = dict(path="", build=default_build(self.species), vtype="auto", ploidy="",
                        sample="", gain="0.2", loss="-0.2")
        self.v = {k: tk.StringVar(value=val) for k, val in defaults.items()}
        self.center = tk.BooleanVar(value=True)
        # The Grey locus on ECA25 is a germline duplication, so these two are what tell a gain
        # there apart from the horse's own genotype. They default to the cautious answer.
        self.grey = tk.StringVar(value=GREY_STATES[0])
        self.matched_normal = tk.BooleanVar(value=False)
        top.columnconfigure(0, weight=1)
        top.rowconfigure(4, weight=2)
        top.rowconfigure(6, weight=1)

        head = ttk.Label(top, padding=(12, 10, 12, 0), wraplength=980, justify="left",
                         text="%s. %s" % (species_label(self.species),
                                          BUILDS[self.species][default_build(self.species)]["label"]))
        head.grid(row=0, column=0, sticky="ew")

        row = ttk.Frame(top, padding=(12, 6, 12, 0))
        row.grid(row=1, column=0, sticky="ew")
        row.columnconfigure(1, weight=1)
        ttk.Label(row, text="Copy-number segment file").grid(row=0, column=0, sticky="w")
        ttk.Entry(row, textvariable=self.v["path"]).grid(row=0, column=1, sticky="ew", padx=6)
        ttk.Button(row, text="Browse...", command=self.browse).grid(row=0, column=2)
        ttk.Button(row, text="Save example file...", command=self.save_example).grid(
            row=0, column=3, padx=(6, 0))

        opts = ttk.Frame(top, padding=(12, 8, 12, 0))
        opts.grid(row=2, column=0, sticky="ew")
        col = 0
        for label, key, width, values in (("Genome build", "build", 10,
                                           list(BUILDS[self.species])),
                                          ("Values", "vtype", 6, ["auto", "cn", "log2"]),
                                          ("Ploidy", "ploidy", 6, None),
                                          ("Sample", "sample", 12, None),
                                          ("Gain at", "gain", 6, None),
                                          ("Loss at", "loss", 6, None)):
            ttk.Label(opts, text=label).grid(row=0, column=col, padx=(0, 4))
            if values:
                widget = ttk.Combobox(opts, textvariable=self.v[key], values=values, width=width,
                                      state="readonly")
            else:
                widget = ttk.Entry(opts, textvariable=self.v[key], width=width)
            widget.grid(row=0, column=col + 1, padx=(0, 12))
            col += 2
        # The checkbox and the button sit on their own row: on the eight fields' row they ran
        # off the right edge of the window at its opening width, and Analyze could not be reached.
        actions = ttk.Frame(opts)
        actions.grid(row=1, column=0, columnspan=col, sticky="w", pady=(8, 0))
        ttk.Checkbutton(actions, text="Centre log2 on median", variable=self.center).grid(
            row=0, column=0, padx=(0, 12))
        ttk.Button(actions, text="Analyze", command=self.run).grid(row=0, column=1)
        if self.species == "horse":
            gate = ttk.Frame(opts)
            gate.grid(row=2, column=0, columnspan=col, sticky="w", pady=(8, 0))
            ttk.Label(gate, text="Grey").grid(row=0, column=0, padx=(0, 4))
            ttk.Combobox(gate, textvariable=self.grey, values=list(GREY_STATES), width=10,
                         state="readonly").grid(row=0, column=1, padx=(0, 12))
            ttk.Checkbutton(gate, text="Matched normal from the same horse analysed",
                            variable=self.matched_normal).grid(row=0, column=2, padx=(0, 12))
            ttk.Label(gate, wraplength=820, justify="left", foreground="#587083",
                      text="The Grey locus duplication in STX17 intron 6 is germline, so a gain "
                           "over ECA25 can be the horse's own genotype. Suggestions that target "
                           "it are withheld until the horse is recorded as not grey and a matched "
                           "normal is analysed alongside the tumour.").grid(
                row=1, column=0, columnspan=3, sticky="w", pady=(4, 0))

        self.summary = ttk.Label(top, wraplength=980, justify="left", padding=(12, 8))
        self.summary.grid(row=3, column=0, sticky="ew")

        table = ttk.Frame(top, padding=(12, 0))
        table.grid(row=4, column=0, sticky="nsew")
        table.columnconfigure(0, weight=1)
        table.rowconfigure(0, weight=1)
        self.unit_tree = ttk.Treeview(table, columns=("cov", "mean", "gain", "loss", "call"),
                                      height=11, selectmode="browse")
        word = unit_word(self.species).capitalize()
        for name, text, width in (("#0", word, 110), ("cov", "Covered", 80),
                                  ("mean", "Mean log2", 90), ("gain", "Gained", 80),
                                  ("loss", "Lost", 80), ("call", "Call", 110)):
            self.unit_tree.heading(name, text=text)
            self.unit_tree.column(name, width=width, anchor="w")
        self.unit_tree.tag_configure("gain", foreground="#0b5cad")
        self.unit_tree.tag_configure("loss", foreground="#b3261e")
        bar = ttk.Scrollbar(table, orient="vertical", command=self.unit_tree.yview)
        self.unit_tree.configure(yscrollcommand=bar.set)
        self.unit_tree.grid(row=0, column=0, sticky="nsew")
        bar.grid(row=0, column=1, sticky="ns")

        ttk.Label(top, text="Suggested designs", font=self.app.bold,
                  padding=(12, 8, 12, 2)).grid(row=5, column=0, sticky="w")
        recs = ttk.Frame(top, padding=(12, 0))
        recs.grid(row=6, column=0, sticky="nsew")
        recs.columnconfigure(0, weight=1)
        recs.rowconfigure(0, weight=1)
        self.rec_tree = ttk.Treeview(recs, columns=("kind",), height=7, selectmode="browse")
        self.rec_tree.heading("#0", text="Design")
        self.rec_tree.heading("kind", text="Strategy")
        self.rec_tree.column("#0", width=480, anchor="w")
        self.rec_tree.column("kind", width=300, anchor="w")
        self.rec_tree.bind("<<TreeviewSelect>>", self.on_select)
        rsb = ttk.Scrollbar(recs, orient="vertical", command=self.rec_tree.yview)
        self.rec_tree.configure(yscrollcommand=rsb.set)
        self.rec_tree.grid(row=0, column=0, sticky="nsew")
        rsb.grid(row=0, column=1, sticky="ns")

        self.reason = ttk.Label(top, wraplength=980, justify="left", padding=(12, 6),
                                foreground="#587083")
        self.reason.grid(row=7, column=0, sticky="ew")
        actions = ttk.Frame(top, padding=(12, 0, 12, 10))
        actions.grid(row=8, column=0, sticky="ew")
        ttk.Button(actions, text="Use selected in vector designer",
                   command=self.use_selected).pack(side="left")
        ttk.Button(actions, text="Save report...", command=self.save_report).pack(side="left", padx=6)
        ttk.Label(actions, foreground="#587083",
                  text="The vector cannot sense aneuploidy. Selectivity comes from delivery and "
                       "the promoter.").pack(side="right")

    def browse(self) -> None:
        path = filedialog.askopenfilename(title="Open a copy-number segment file", filetypes=[
            ("Segment files", "*.seg *.tsv *.txt *.csv"), ("All files", "*.*")])
        if path:
            self.v["path"].set(path)

    def save_example(self) -> None:
        path = filedialog.asksaveasfilename(title="Save the synthetic example file",
                                            defaultextension=".tsv",
                                            initialfile="example_%s_segments.tsv" % self.species)
        if not path:
            return
        build = self.v["build"].get()
        try:
            with open(path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(example_cnv_text(self.species,
                                          build if build in BUILDS[self.species] else ""))
        except OSError as exc:
            messagebox.showerror("Could not write the file", str(exc))
            return
        self.v["path"].set(path)

    def run(self) -> None:
        path = self.v["path"].get().strip()
        if not path:
            messagebox.showinfo("Choose a file", "Choose a copy-number segment file first, or save "
                                                 "the example file to try the analysis.")
            return
        try:
            with open(path, "r", encoding="utf-8", errors="replace") as fh:
                text = fh.read()
            ploidy = float(self.v["ploidy"].get()) if self.v["ploidy"].get().strip() else None
            gain, loss = float(self.v["gain"].get()), float(self.v["loss"].get())
            sample = self.v["sample"].get().strip() or None
            segments, vtype, notes, sample_name = parse_segments(text, self.v["vtype"].get(),
                                                                 sample, self.species)
            grey = self.grey.get() if self.species == "horse" else "unknown"
            result = analyze_aneuploidy(segments, self.species, self.v["build"].get(), vtype,
                                        ploidy, self.center.get(), gain, loss, sample_name, notes,
                                        grey, self.matched_normal.get())
        except (ValueError, OSError) as exc:
            messagebox.showerror("Could not analyze the file", str(exc))
            return
        self.result = result
        self.recs = recommend(result, self.app.tumor_key())
        self.show()

    def show(self) -> None:
        res = self.result
        whole = ("; whole chromosomes: " + ", ".join(res.whole_chromosomes)
                 if res.whole_chromosomes else "")
        matches = matching_tumors(res)
        match_text = ""
        if matches:
            match_text = " Partly matches: " + ", ".join(
                "%s (%d/%d)" % (TUMORS[res.species][k]["label"], hit, total)
                for k, hit, total in matches) + "."
        self.summary.configure(
            text="Aneuploidy score %d of %d %s (%s, %s; %s, for orientation only). "
                 "%.0f%% of the covered genome is gained or lost%s.%s %s"
                 % (res.score, n_units(res.species, res.build),
                    unit_word(res.species, res.build, plural=True),
                    count_noun(res.gains, "gain"), count_noun(res.losses, "loss", "losses"),
                    aneuploidy_level(res.score, n_units(res.species, res.build)),
                    res.fga, whole, match_text, " ".join(res.notes)))
        self.unit_tree.delete(*self.unit_tree.get_children())
        for u in res.units:
            self.unit_tree.insert("", "end", text=u.unit, tags=(u.call.replace(" ", "_"),),
                                  values=("%.0f%%" % (u.coverage * 100), "%+.2f" % u.mean_lr,
                                          "%.0f%%" % (u.frac_gain * 100),
                                          "%.0f%%" % (u.frac_loss * 100), u.call))
        self.rec_tree.delete(*self.rec_tree.get_children())
        for i, r in enumerate(self.recs):
            self.rec_tree.insert("", "end", iid=str(i), text="%d. %s: %s" % (i + 1, r.title, r.gene),
                                 values=(STRATEGIES[r.strategy]["name"],))
        self.reason.configure(text="Select a suggestion to read why it was made.")

    def on_select(self, _event=None) -> None:
        selected = self.rec_tree.selection()
        if selected:
            self.reason.configure(text=self.recs[int(selected[0])].reason)

    def use_selected(self) -> None:
        selected = self.rec_tree.selection()
        if self.result is None or not selected:
            messagebox.showinfo("Choose a suggestion", "Run the analysis and select a suggestion "
                                                       "first.")
            return
        rec = self.recs[int(selected[0])]
        self.app.apply_recommendation(rec, basis_text(self.result, rec))
        self.top.destroy()

    def save_report(self) -> None:
        if self.result is None:
            return
        path = filedialog.asksaveasfilename(title="Save the report", defaultextension=".txt",
                                            initialfile="copy_number_report.txt")
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(aneuploidy_report(self.result, self.recs))
        except OSError as exc:
            messagebox.showerror("Could not write the file", str(exc))
