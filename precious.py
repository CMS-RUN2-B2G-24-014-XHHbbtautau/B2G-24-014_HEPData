#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unified HEPData submission builder (combines your 3 working scripts into ONE).

It can (optionally) add tables for:
  A) Shape plots (tt/lt, Figure 2/3 style) from one or more ROOT datasets/prefixes  [code 1]
  B) Post-fit SR/SB MX (Figure 4 style) from a ROOT file with PostFit/... dirs     [code 2]
  C) Limit curves (Figure 5 style) from two JSON files (spin-0, spin-2)           [code 3]

All selected tables go into ONE hepdata_lib Submission() and one submission.tar.gz.

Example usage:
  # 1) shapes only
  ./make_submission_all.py --outdir out \
    --shapes_dataset hepdata_input.root|PlotsBeforeFR_HepData/Run2 \
    --pdfdir pdfs --attach_pdf_resource

  # 2) postfit only
  ./make_submission_all.py --outdir out \
    --postfit_rootfile postfit.root --postfit_base PostFit/Run2/combined/shapes_fit_b --postfit_plot MX \
    --postfit_make_pull --pdfdir pdfs --attach_pdf_resource

  # 3) limits only
  ./make_submission_all.py --outdir out \
    --limits_spin0_json limits_spin0.json --limits_spin2_json limits_spin2.json \
    --pdfdir pdfs --attach_pdf_resource

  # 4) all together
  ./make_submission_all.py --outdir out \
    --shapes_dataset shapes.root|PlotsBeforeFR_HepData/Run2 --shapes_make_ratio \
    --postfit_rootfile postfit.root --postfit_make_pull \
    --limits_spin0_json limits_spin0.json --limits_spin2_json limits_spin2.json \
    --pdfdir pdfs --attach_pdf_resource
"""

import os
import re
import json
import argparse
import ctypes

import ROOT
from hepdata_lib import Submission, Table, Variable, Uncertainty


# =============================================================================
# Common helpers
# =============================================================================

def attach_pdf(table, pdfdir, pdfname, attach_pdf_resource):
    """Attach plot PDF (thumbnail + optional full PDF resource)."""
    if not pdfdir or not pdfname:
        return
    pdf_path = os.path.join(pdfdir, pdfname)
    if not os.path.exists(pdf_path):
        print("[WARN] PDF not found:", pdf_path)
        return

    try:
        table.add_image(pdf_path)
    except Exception as e:
        print("[WARN] table.add_image failed for {}: {}".format(pdf_path, e))

    if attach_pdf_resource:
        table.add_additional_resource("Plot PDF", pdf_path, copy_file=True)


def get_obj(root_file, path, required=True):
    """ROOT safe-get with optional debug."""
    obj = root_file.Get(path)
    if obj:
        return obj

    if required:
        parent = "/".join(path.split("/")[:-1])
        d = root_file.Get(parent)
        print("\n[DEBUG] Missing object:", path)
        print("[DEBUG] Parent dir:", parent, "->", "FOUND" if d else "NOT FOUND")
        if d and hasattr(d, "GetListOfKeys"):
            print("[DEBUG] Keys in parent:")
            for k in d.GetListOfKeys():
                print("   ", k.GetName(), k.GetClassName())
        raise RuntimeError("Missing object: %s" % path)
    return None


def autodetect_topdir(root_file):
    keys = root_file.GetListOfKeys()
    if keys and keys.GetSize() == 1:
        return keys.At(0).GetName()
    names = []
    if keys:
        for i in range(keys.GetSize()):
            names.append(keys.At(i).GetName())
    raise RuntimeError("Ambiguous top-level keys (expected 1): %s" % ", ".join(names))


def parse_dataset_spec(spec):
    """
    Format: ROOTFILE|ROOTPREFIX
    Example: hepdata_input_hadd.root|PlotsBeforeFR_HepData_Dec_27_25/Run2
    """
    parts = spec.split("|")
    if len(parts) != 2:
        raise RuntimeError("Bad --shapes_dataset spec. Expected ROOTFILE|ROOTPREFIX")
    rootfile = parts[0].strip()
    rootprefix = parts[1].strip().strip("/")
    return rootfile, rootprefix


def resolve_fullprefix(f, rootprefix):
    """
    If user passes 'Run2/...' but file has a single topdir 'PlotsBeforeFR_...'
    prepend it automatically.
    """
    top = autodetect_topdir(f)
    if rootprefix == top or rootprefix.startswith(top + "/"):
        return rootprefix
    return top + "/" + rootprefix


def _is_zero(v, tol=0.0):
    return abs(float(v)) <= tol


def drop_all_zero_bins(x_edges, columns, tol=0.0):
    """
    x_edges: list[(lo,hi)] length N
    columns: dict -> each value is a dict with keys:
        - "values": list length N (required)
        - "unc": list length N (optional) OR list[(lo,hi)] for asymm (optional)
    Drops bins i where ALL available columns have value==0 (within tol).
    Returns (x_edges_new, columns_new, kept_indices).
    """
    n = len(x_edges)
    if n == 0:
        return x_edges, columns, []

    keep = []
    for i in range(n):
        any_nonzero = False
        for col in columns.values():
            vals = col.get("values", None)
            if vals is None:
                continue
            if not _is_zero(vals[i], tol=tol):
                any_nonzero = True
                break
        if any_nonzero:
            keep.append(i)

    x2 = [x_edges[i] for i in keep]

    cols2 = {}
    for name, col in columns.items():
        vals = col.get("values", None)
        unc = col.get("unc", None)
        col2 = dict(col)
        if vals is not None:
            col2["values"] = [vals[i] for i in keep]
        if unc is not None:
            col2["unc"] = [unc[i] for i in keep]
        cols2[name] = col2

    return x2, cols2, keep


# --- ROOT conversions ---
def th1_to_binned_edges(h):
    nb = h.GetNbinsX()
    ax = h.GetXaxis()
    edges = []
    for i in range(1, nb + 1):
        lo = float(ax.GetBinLowEdge(i))
        hi = float(ax.GetBinUpEdge(i))
        edges.append((lo, hi))
    return edges


def th1_to_values_and_symerr(h):
    nb = h.GetNbinsX()
    vals, err = [], []
    for i in range(1, nb + 1):
        vals.append(float(h.GetBinContent(i)))
        err.append(float(h.GetBinError(i)))
    return vals, err


def th1_to_values_and_poisson_asymm(h):
    """
    If TH1 has kPoisson or provides GetBinErrorLow/Up, use asymm errors; else symmetric fallback.
    """
    nb = h.GetNbinsX()
    vals, elo, ehi = [], [], []
    has_poisson = hasattr(h, "GetBinErrorLow") and hasattr(h, "GetBinErrorUp")
    for i in range(1, nb + 1):
        v = float(h.GetBinContent(i))
        vals.append(v)
        if has_poisson:
            elo.append(float(h.GetBinErrorLow(i)))
            ehi.append(float(h.GetBinErrorUp(i)))
        else:
            e = float(h.GetBinError(i))
            elo.append(e)
            ehi.append(e)
    return vals, elo, ehi


def tgraph_to_xyey_asymm(g):
    n = g.GetN()
    x, y, eyl, eyh = [], [], [], []
    for i in range(n):
        xi = ctypes.c_double(0.0)
        yi = ctypes.c_double(0.0)
        g.GetPoint(i, xi, yi)
        x.append(float(xi.value))
        y.append(float(yi.value))

        if hasattr(g, "GetErrorYlow") and hasattr(g, "GetErrorYhigh"):
            eyl.append(float(g.GetErrorYlow(i)))
            eyh.append(float(g.GetErrorYhigh(i)))
        else:
            eyl.append(0.0)
            eyh.append(0.0)
    return x, y, eyl, eyh


# =============================================================================
# Module A (Code 1): shape plots (tt/lt etc.)
# =============================================================================

# 1) Process labels (HEPData/MathJax-friendly)
DEFAULT_PROC_MAP = [
    ("data_hist", "Data"),
    ("bkg_VV", "VV"),
    ("bkg_WJets", "W+jets"),
    ("bkg_DY", "Drell--Yan"),
    ("bkg_ST", r"$t$"),
    ("bkg_TT", r"$t\bar{t}$"),
    ("bkg_total", "Total background"),
    # You can keep/extend explicit signals here if you want fixed ordering.
    ("sig_m2000_scaled", r"2 TeV spin-0, $\sigma(X\to HH)=0.1~\mathrm{pb}$"),
]

# 2) Custom per-plot metadata mapping
DEFAULT_PLOT_META = {
    ("tt", "fastmtt_mass"): {
        "name": "Figure 2a",
        "xname": r"$M_{H(\tau\tau)}$",
        "xunit": "GeV",
        "location": "Data from Figure 2 (left)",
        "pdf": "Figure_002-a.pdf",
        "description": r"""Distribution of the invariant mass of the di-$\tau$ system, reconstructed with the FastMTT algorithm, after the full event selection in the $\tau_{\mathrm{h}}\tau_{\mathrm{h}}$ channel. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. The $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where a solid black triangle indicates those bins where the ratio exceeds the axis range.""".strip(),
    },
    ("lt", "fastmtt_mass"): {
        "name": "Figure 2b",
        "xname": r"$M_{H(\tau\tau)}$",
        "xunit": "GeV",
        "location": "Data from Figure 2 (right)",
        "pdf": "Figure_002-b.pdf",
        "description": r"""Distribution of the invariant mass of the di-$\tau$ system, reconstructed with the FastMTT algorithm, after the full event selection in the $\ell\tau_{\mathrm{h}}$ channel. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. The $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where a solid black triangle indicates those bins where the ratio exceeds the axis range.""".strip(),
    },
    ("tt", "fatjet_pnetmass_nominal"): {
        "name": "Figure 3a",
        "xname": r"$M_{H(b\bar{b})}$",
        "xunit": "GeV",
        "location": "Data from Figure 3 (left)",
        "pdf": "Figure_003-a.pdf",
        "description": r"""Distribution of $M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})}$ obtained from the leading AK8 jet in the event after the full event selection for the $\tau_{\mathrm{h}}\tau_{\mathrm{h}}$ channel. The signal-enriched region (SR) is defined as $100 < M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})} < 150\ \mathrm{GeV}$. The sideband (SB) is immediately adjacent to the SR, on either side. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. The $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where a solid black triangle indicates those bins where the ratio exceeds the axis range.""".strip(),
    },
    ("lt", "fatjet_pnetmass_nominal"): {
        "name": "Figure 3b",
        "xname": r"$M_{H(b\bar{b})}$",
        "xunit": "GeV",
        "location": "Data from Figure 3 (right)",
        "pdf": "Figure_003-b.pdf",
        "description": r"""Distribution of $M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})}$ obtained from the leading AK8 jet in the event after the full event selection for the $\ell\tau_{\mathrm{h}}$ channel. The signal-enriched region (SR) is defined as $100 < M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})} < 150\ \mathrm{GeV}$. The sideband (SB) is immediately adjacent to the SR, on either side. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. The $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where a solid black triangle indicates those bins where the ratio exceeds the axis range.""".strip(),
    },
}


def list_sig_hists_in_dir(f, base_dir):
    """List sig_* histograms directly under base_dir."""
    d = f.Get(base_dir)
    if not d or not hasattr(d, "GetListOfKeys"):
        return []
    out = []
    for k in d.GetListOfKeys():
        name = k.GetName()
        if name.startswith("sig_"):
            out.append(name)
    out.sort()
    return out


def add_shapes_tables(
    sub: Submission,
    dataset_specs,
    plot_meta=DEFAULT_PLOT_META,
    proc_map=DEFAULT_PROC_MAP,
    pdfdir="",
    attach_pdf_resource=False,
    xunit_default="GeV",
    xname_default="",
    make_ratio=False,
    auto_signals=False,
    drop_zero_bins=True,
):
    """
    Builds Figure 2/3 style tables for each dataset_spec and each (chan, plot) in plot_meta.
    """
    for spec in dataset_specs:
        rootfile, rootprefix = parse_dataset_spec(spec)

        f = ROOT.TFile.Open(rootfile)
        if (not f) or f.IsZombie():
            raise RuntimeError("Could not open ROOT file: %s" % rootfile)

        fullprefix = resolve_fullprefix(f, rootprefix)

        for (chan, plot), meta in plot_meta.items():
            plotdir = f"{fullprefix}/{chan}/{plot}"

            table = Table(meta["name"])
            table.location = meta.get("location", "")
            desc = meta.get("description", "")
            if desc:
                table.description = desc

            attach_pdf(table, pdfdir, meta.get("pdf", ""), attach_pdf_resource)

            # Read binning from data_hist
            h_data = get_obj(f, plotdir + "/data_hist", required=True)
            try:
                h_data.SetBinErrorOption(ROOT.TH1.kPoisson)
            except Exception:
                pass

            x_edges = th1_to_binned_edges(h_data)

            # Optional total bkg uncertainty band from bkg_total_unc_hist
            total_unc = None
            h_unc = get_obj(f, plotdir + "/bkg_total_unc_hist", required=False)
            if h_unc:
                _, total_unc = th1_to_values_and_symerr(h_unc)

            xlab = meta.get("xname") or (xname_default if xname_default else plot)
            xunit = meta.get("xunit") or xunit_default

            # Collect columns
            columns = {}

            # Build process order list
            proc_order = list(proc_map)

            # If requested, append any sig_* found (not already in proc_map)
            if auto_signals:
                sigs = list_sig_hists_in_dir(f, plotdir)
                existing = set([p for p, _ in proc_order])
                for s in sigs:
                    if s not in existing:
                        proc_order.append((s, s.replace("sig_", "Signal: ")))

            for objname, label in proc_order:
                h = get_obj(f, plotdir + "/" + objname, required=False)
                if not h:
                    continue

                if objname == "data_hist":
                    yvals, elo, ehi = th1_to_values_and_poisson_asymm(h)
                    columns[objname] = {
                        "label": "Data",
                        "values": yvals,
                        "unc": list(zip([-e for e in elo], ehi)),
                        "unc_name": "Poisson errors",
                        "unc_asymm": True,
                    }
                    continue

                yvals, _ = th1_to_values_and_symerr(h)
                col = {"label": label, "values": yvals}

                # Only total background gets the total uncertainty band
                if objname == "bkg_total" and total_unc is not None:
                    col["unc"] = total_unc
                    col["unc_name"] = "total uncertainty"
                    col["unc_asymm"] = False

                columns[objname] = col

            # Optionally drop all-zero bins (across all available columns)
            x_edges2, columns2 = x_edges, columns
            if drop_zero_bins:
                x_edges2, columns2, _kept = drop_all_zero_bins(x_edges, columns, tol=0.0)
                if len(x_edges2) == 0:
                    print(f"[WARN] All bins are zero for {chan}/{plot}. Skipping table {meta['name']}.")
                    continue

            # Independent variable
            xvar = Variable(xlab, is_independent=True, is_binned=True, units=xunit)
            xvar.values = x_edges2
            table.add_variable(xvar)

            # Write columns in the requested order
            for objname, _label in proc_order:
                if objname not in columns2:
                    continue
                col = columns2[objname]

                y = Variable(col["label"], is_independent=False, is_binned=False)
                y.values = col["values"]

                if "unc" in col:
                    if col.get("unc_asymm", False):
                        u = Uncertainty(col.get("unc_name", "unc"), is_symmetric=False)
                        u.values = col["unc"]
                    else:
                        u = Uncertainty(col.get("unc_name", "unc"), is_symmetric=True)
                        u.values = col["unc"]
                    y.add_uncertainty(u)

                table.add_variable(y)

            sub.add_table(table)

            # Optional ratio table
            if make_ratio:
                g_ratio = get_obj(f, plotdir + "/ratio", required=False)
                if g_ratio:
                    xr, yr, eyl, eyh = tgraph_to_xyey_asymm(g_ratio)

                    rtab = Table(f"{meta['name']}_ratio")
                    rtab.location = (meta.get("location", "") + " (ratio panel)").strip()

                    xrr = Variable(xlab, is_independent=True, is_binned=False, units=xunit)
                    xrr.values = xr
                    rtab.add_variable(xrr)

                    yrr = Variable("Data/Bkg", is_independent=False, is_binned=False, units="")
                    yrr.values = yr

                    u = Uncertainty("stat", is_symmetric=False)
                    u.values = list(zip([-e for e in eyl], eyh))
                    yrr.add_uncertainty(u)

                    rtab.add_variable(yrr)
                    sub.add_table(rtab)

        f.Close()


# =============================================================================
# Module B (Code 2): post-fit SR/SB MX
# =============================================================================

XEDGE_SCALE_DEFAULT = 1.0 / 1000.0   # GeV -> TeV
SIG_SCALE_LABEL_DEFAULT = r"$\sigma(X\to HH)=1~\mathrm{fb}$"

DEFAULT_REGION_META = {
    "SR": {
        "table_name": "Figure 4a",
        "location": "Data from Figure 4 (left)",
        "xname": r"$M_{X}$",
        "xunit": "GeV",
        "description": r"""Post-fit reconstructed mass distribution of resonance $X$ in the SR after applying all selection criteria, for the sum of the $\tau_{\mathrm{h}}\tau_{\mathrm{h}}$ and $\ell\tau_{\mathrm{h}}$ channels. Minor background contributions are grouped into a single category labeled "Other". Also shown are several signal predictions in dashed colored lines for visualization only. The lower panels show the "Pull" defined as $(\mathrm{Data}-\mathrm{Prediction})/\mathrm{Prediction\ uncertainty}$. """.strip(),
        "pdf": "Figure_004-a.pdf",
    },
    "SB": {
        "table_name": "Figure 4b",
        "location": "Data from Figure 4 (right)",
        "xname": r"$M_{X}$",
        "xunit": "GeV",
        "description": r"""Post-fit reconstructed mass distribution of resonance $X$ in the SB after applying all selection criteria, for the sum of the $\tau_{\mathrm{h}}\tau_{\mathrm{h}}$ and $\ell\tau_{\mathrm{h}}$ channels. Minor background contributions are grouped into a single category labeled "Other". The lower panels show the "Pull" defined as $(\mathrm{Data}-\mathrm{Prediction})/\mathrm{Prediction\ uncertainty}$. """.strip(),
        "pdf": "Figure_004-b.pdf",
    },
}


def pretty_signal_label(sig_name: str, sig_scale_label: str) -> str:
    name = sig_name
    if name.startswith("sig_"):
        name = name[len("sig_"):]
    low = name.lower()

    spin = None
    if "radion" in low:
        spin = "0"
    elif "graviton" in low:
        spin = "2"

    m = re.search(r"(\d{4})", low)
    if not m:
        return sig_name

    mgev = int(m.group(1))
    tev = mgev / 1000.0
    tev_str = f"{int(tev)}" if abs(tev - int(tev)) < 1e-9 else f"{tev:g}"

    if spin is not None:
        return f"{tev_str} TeV spin-{spin}, {sig_scale_label}"
    return f"{tev_str} TeV, {sig_scale_label}"


def build_postfit_main_table(
    sub, f, region_dir, meta,
    x_title, x_unit_in,
    x_edge_scale,
    x_unit_out,
    sig_scale_label,
    pdfdir="", attach_pdf_resource=False, include_signals=True,
):
    """
    Uncertainty policy (as in your code 2):
      - Data: Poisson asymmetric uncertainties
      - Total background: ONLY "total uncertainty" from bkg_total_unc_hist (no stat)
      - Other components + signals: NO uncertainties
    """
    h_data = get_obj(f, region_dir + "/data_hist", required=True)
    h_tot  = get_obj(f, region_dir + "/bkg_total", required=True)

    h_top    = get_obj(f, region_dir + "/bkg_top", required=False)
    h_others = get_obj(f, region_dir + "/bkg_others", required=False)
    h_band   = get_obj(f, region_dir + "/bkg_total_unc_hist", required=False)

    # Independent variable
    x_edges_in = th1_to_binned_edges(h_data)
    x_edges_out = [(lo * x_edge_scale, hi * x_edge_scale) for (lo, hi) in x_edges_in]

    xvar = Variable(x_title, is_independent=True, is_binned=True, units=x_unit_out)
    xvar.values = x_edges_out

    tab = Table(meta["table_name"])
    tab.location = meta.get("location", "")
    if meta.get("description"):
        tab.description = meta["description"]

    attach_pdf(tab, pdfdir, meta.get("pdf", ""), attach_pdf_resource)
    tab.add_variable(xvar)

    # Data with Poisson asymm
    yvals, elo, ehi = th1_to_values_and_poisson_asymm(h_data)
    ydata = Variable("Data", is_independent=False, is_binned=False)
    ydata.values = yvals
    ustat = Uncertainty("Poisson errors", is_symmetric=False)
    ustat.values = list(zip([-e for e in elo], ehi))
    ydata.add_uncertainty(ustat)
    tab.add_variable(ydata)

    # Helper: add MC hist with NO uncertainties (ignore stat)
    def add_mc_no_unc(hist, label):
        vals, _ = th1_to_values_and_symerr(hist)
        y = Variable(label, is_independent=False, is_binned=False)
        y.values = vals
        tab.add_variable(y)

    if h_top:
        add_mc_no_unc(h_top, r"$t\bar{t}$ + $t$")
    if h_others:
        add_mc_no_unc(h_others, "Other")

    # Total background: ONLY total uncertainty band
    vals_tot, _ = th1_to_values_and_symerr(h_tot)
    ytot = Variable("Total background", is_independent=False, is_binned=False)
    ytot.values = vals_tot

    if h_band:
        _, err_band = th1_to_values_and_symerr(h_band)
        utot = Uncertainty("total uncertainty", is_symmetric=True)
        utot.values = err_band
        ytot.add_uncertainty(utot)

    tab.add_variable(ytot)

    # Signals: auto-discover sig_* (no uncertainties)
    if include_signals:
        sig_names = list_sig_hists_in_dir(f, region_dir)
        if sig_names:
            print(f"[DEBUG] Signals in {region_dir}:")
            for s in sig_names:
                print("   ", s, "->", pretty_signal_label(s, sig_scale_label))

        for s in sig_names:
            hs = get_obj(f, region_dir + "/" + s, required=False)
            if not hs:
                continue
            add_mc_no_unc(hs, pretty_signal_label(s, sig_scale_label))

    sub.add_table(tab)


def build_postfit_pull_table(sub, f, region_dir, table_name, location, x_title, x_unit):
    h_pull = get_obj(f, region_dir + "/pull_hist", required=False)
    if not h_pull:
        return

    x_edges = th1_to_binned_edges(h_pull)
    xvar = Variable(x_title, is_independent=True, is_binned=True, units=x_unit)
    xvar.values = x_edges

    vals, _ = th1_to_values_and_symerr(h_pull)  # Pull is stored in bin content; err unused
    tab = Table(table_name)
    tab.location = location

    tab.add_variable(xvar)
    y = Variable("Pull", is_independent=False, is_binned=False, units="")
    y.values = vals
    tab.add_variable(y)

    sub.add_table(tab)


def add_postfit_tables(
    sub: Submission,
    rootfile: str,
    base: str,
    plot: str,
    region_meta=DEFAULT_REGION_META,
    x_title=r"$M_{X}$",
    x_unit_in="GeV",
    x_edge_scale=XEDGE_SCALE_DEFAULT,
    x_unit_out="TeV",
    sig_scale_label=SIG_SCALE_LABEL_DEFAULT,
    pdfdir="",
    attach_pdf_resource=False,
    make_pull=False,
):
    f = ROOT.TFile.Open(rootfile)
    if (not f) or f.IsZombie():
        raise RuntimeError("Could not open ROOT file: %s" % rootfile)

    base = base.strip("/")
    plot = plot.strip("/")

    sr_dir = f"{base}/SR/{plot}"
    sb_dir = f"{base}/SB/{plot}"

    # SR
    build_postfit_main_table(
        sub, f, sr_dir, region_meta["SR"],
        x_title=x_title, x_unit_in=x_unit_in,
        x_edge_scale=x_edge_scale, x_unit_out=x_unit_out,
        sig_scale_label=sig_scale_label,
        pdfdir=pdfdir, attach_pdf_resource=attach_pdf_resource,
    )

    # SB
    build_postfit_main_table(
        sub, f, sb_dir, region_meta["SB"],
        x_title=x_title, x_unit_in=x_unit_in,
        x_edge_scale=x_edge_scale, x_unit_out=x_unit_out,
        sig_scale_label=sig_scale_label,
        pdfdir=pdfdir, attach_pdf_resource=attach_pdf_resource,include_signals=False,
    )

    if make_pull:
        build_postfit_pull_table(
            sub, f, sr_dir,
            table_name=region_meta["SR"]["table_name"] + "_pull",
            location=(region_meta["SR"].get("location", "") + " (bottom panel)").strip(),
            x_title=x_title, x_unit=x_unit_in,
        )
        build_postfit_pull_table(
            sub, f, sb_dir,
            table_name=region_meta["SB"]["table_name"] + "_pull",
            location=(region_meta["SB"].get("location", "") + " (bottom panel)").strip(),
            x_title=x_title, x_unit=x_unit_in,
        )

    f.Close()
    print("[INFO] Postfit SR dir used:", sr_dir)
    print("[INFO] Postfit SB dir used:", sb_dir)


# =============================================================================
# Module C (Code 3): limits from JSON (spin0/spin2)
# =============================================================================

DEFAULT_FIG_META_LIMITS = {
    "spin0": {
        "table_name": "Figure 5a",
        "location": "Data from Figure 5 (left)",
        "description": r"""Expected and observed upper limits at 95% CL on the production cross section of resonant HH production for a spin-0 narrow resonance. This calculation assumes SM branching fractions of the H boson as discussed in Sec.1. The observed limits are higher than the expected limits for mass points above 2.5 TeV, primarily because of the excess of events visible in the highest bin of Fig.4 (left).""".strip(),
        "xname": r"$M_{X}$",
        "pdf": "Figure_005-a.pdf",
    },
    "spin2": {
        "table_name": "Figure 5b",
        "location": "Data from Figure 5 (right)",
        "xname": r"$M_{X}$",
        "description": r"""Expected and observed upper limits at 95% CL on the production cross section of resonant HH production for a spin-2 narrow resonance. This calculation assumes SM branching fractions of the H boson as discussed in Sec.1. The observed limits are higher than the expected limits for mass points above 2.5 TeV, primarily because of the excess of events visible in the highest bin of Fig.4 (left).""".strip(),
        "pdf": "Figure_005-b.pdf",
    },
}


def load_limits_json(json_path):
    """
    Expected JSON:
      {
        "1.0": {"exp-2":..., "exp-1":..., "exp0":..., "exp+1":..., "exp+2":..., "obs":...},
        ...
      }
    Mass keys should be numeric strings.
    """
    with open(json_path, "r") as f:
        d = json.load(f)

    rows = []
    for k, v in d.items():
        try:
            mx = float(k)
        except Exception:
            raise RuntimeError(f"Mass key '{k}' is not a float. Convert keys to numeric strings.")

        if "exp0" not in v:
            raise RuntimeError(f"Missing 'exp0' for mass={k} in {json_path}")

        rows.append({
            "mx": mx,
            "exp-2": float(v.get("exp-2")) if "exp-2" in v else None,
            "exp-1": float(v.get("exp-1")) if "exp-1" in v else None,
            "exp0":  float(v.get("exp0")),
            "exp+1": float(v.get("exp+1")) if "exp+1" in v else None,
            "exp+2": float(v.get("exp+2")) if "exp+2" in v else None,
            "obs":   float(v.get("obs")) if "obs" in v else None,
        })

    rows.sort(key=lambda r: r["mx"])
    return rows


def build_limits_table(
    sub, json_path, fig_key, fig_meta,
    x_title, x_unit, y_unit,
    pdfdir="", attach_pdf_resource=False,
):
    meta = fig_meta[fig_key]
    rows = load_limits_json(json_path)

    tab = Table(meta["table_name"])
    tab.location = meta.get("location", "")
    if meta.get("description"):
        tab.description = meta["description"]

    attach_pdf(tab, pdfdir, meta.get("pdf", ""), attach_pdf_resource)

    xlab = meta.get("xname", x_title)
    x = Variable(xlab, is_independent=True, is_binned=False, units=x_unit)
    x.values = [r["mx"] for r in rows]
    tab.add_variable(x)

    # Observed (optional)
    obs_vals = [r.get("obs") for r in rows]
    if not all(v is None for v in obs_vals):
        yobs = Variable("Observed exclusion limit", is_independent=False, is_binned=False, units=y_unit)
        yobs.values = obs_vals
        tab.add_variable(yobs)

    # Expected + bands
    exp0 = [r["exp0"] for r in rows]
    yexp = Variable("Expected exclusion limit", is_independent=False, is_binned=False, units=y_unit)
    yexp.values = exp0

    exp_m1 = [r.get("exp-1") for r in rows]
    exp_p1 = [r.get("exp+1") for r in rows]
    exp_m2 = [r.get("exp-2") for r in rows]
    exp_p2 = [r.get("exp+2") for r in rows]

    # 1 sigma
    if (not all(v is None for v in exp_m1)) and (not all(v is None for v in exp_p1)):
        dm1 = [-(e0 - em1) if (em1 is not None) else None for e0, em1 in zip(exp0, exp_m1)]
        dp1 = [ +(ep1 - e0) if (ep1 is not None) else None for e0, ep1 in zip(exp0, exp_p1)]
        u1 = Uncertainty("1σ", is_symmetric=False)
        u1.values = list(zip(dm1, dp1))
        yexp.add_uncertainty(u1)

    # 2 sigma
    if (not all(v is None for v in exp_m2)) and (not all(v is None for v in exp_p2)):
        dm2 = [-(e0 - em2) if (em2 is not None) else None for e0, em2 in zip(exp0, exp_m2)]
        dp2 = [ +(ep2 - e0) if (ep2 is not None) else None for e0, ep2 in zip(exp0, exp_p2)]
        u2 = Uncertainty("2σ", is_symmetric=False)
        u2.values = list(zip(dm2, dp2))
        yexp.add_uncertainty(u2)

    tab.add_variable(yexp)
    sub.add_table(tab)


def add_limits_tables(
    sub: Submission,
    spin0_json: str,
    spin2_json: str,
    fig_meta=DEFAULT_FIG_META_LIMITS,
    x_title=r"$M_{X}$",
    x_unit="TeV",
    y_unit="fb",
    pdfdir="",
    attach_pdf_resource=False,
):
    build_limits_table(
        sub, json_path=spin0_json, fig_key="spin0", fig_meta=fig_meta,
        x_title=x_title, x_unit=x_unit, y_unit=y_unit,
        pdfdir=pdfdir, attach_pdf_resource=attach_pdf_resource,
    )
    build_limits_table(
        sub, json_path=spin2_json, fig_key="spin2", fig_meta=fig_meta,
        x_title=x_title, x_unit=x_unit, y_unit=y_unit,
        pdfdir=pdfdir, attach_pdf_resource=attach_pdf_resource,
    )


# =============================================================================
# Main
# =============================================================================

def main():
    ap = argparse.ArgumentParser()

    # Global
    ap.add_argument("--outdir", required=True, help="Output directory for ONE combined submission")
    ap.add_argument("--pdfdir", default="", help="Directory where PDFs live (optional)")
    ap.add_argument("--attach_pdf_resource", action="store_true",
                    help="Bundle full plot PDFs into tarball (recommended).")
    ap.add_argument("--remove_old", action="store_true",
                    help="Pass remove_old=True to hepdata_lib create_files().")

    # ----------------------
    # Module A: shapes (code 1)
    # ----------------------
    ap.add_argument("--shapes_dataset", action="append", default=[],
                    help="Repeatable. Format: ROOTFILE|ROOTPREFIX (enables shape tables)")
    ap.add_argument("--shapes_make_ratio", action="store_true",
                    help="Also create ratio tables if 'ratio' exists (shape tables).")
    ap.add_argument("--shapes_xunit", default="GeV", help="Default x-axis unit for shapes")
    ap.add_argument("--shapes_xname", default="", help="Default x-axis label override for shapes")
    ap.add_argument("--shapes_auto_signals", action="store_true",
                    help="Auto-include any sig_* histograms found in each shape plotdir.")
    ap.add_argument("--shapes_keep_zero_bins", action="store_true",
                    help="Do NOT drop all-zero bins in shape tables (default drops).")

    # ----------------------
    # Module B: postfit SR/SB (code 2)
    # ----------------------
    ap.add_argument("--postfit_rootfile", default="",
                    help="ROOT file with PostFit/... directories (enables postfit tables)")
    ap.add_argument("--postfit_base", default="PostFit/Run2/combined/shapes_fit_b",
                    help="Base dir up to shapes_fit_b")
    ap.add_argument("--postfit_plot", default="MX", help="Plot directory name under SR/SB (default MX)")
    ap.add_argument("--postfit_x_title", default=r"$M_{X}$", help="Postfit X-axis title")
    ap.add_argument("--postfit_x_unit_in", default="GeV", help="Input histogram x-axis unit (usually GeV)")
    ap.add_argument("--postfit_x_edge_scale", type=float, default=XEDGE_SCALE_DEFAULT,
                    help="Scale applied to bin edges (default 1/1000 for GeV->TeV).")
    ap.add_argument("--postfit_x_unit_out", default="TeV", help="Output unit written in HEPData for bin edges")
    ap.add_argument("--postfit_sig_scale_label", default=SIG_SCALE_LABEL_DEFAULT,
                    help="Text appended in pretty signal labels for postfit tables")
    ap.add_argument("--postfit_make_pull", action="store_true",
                    help="Also create pull tables if pull_hist exists")

    # ----------------------
    # Module C: limits (code 3)
    # ----------------------
    ap.add_argument("--limits_spin0_json", default="", help="Combine summary JSON for spin-0 (enables limits tables)")
    ap.add_argument("--limits_spin2_json", default="", help="Combine summary JSON for spin-2 (enables limits tables)")
    ap.add_argument("--limits_x_title", default=r"$M_{X}$", help="Limits x-axis title")
    ap.add_argument("--limits_x_unit", default="TeV", help="Limits x-axis unit")
    ap.add_argument("--limits_y_unit", default="fb", help="Limits y-axis unit (fb or pb etc.)")

    args = ap.parse_args()

    ROOT.gROOT.SetBatch(True)

    sub = Submission()

    # A) Shapes
    if args.shapes_dataset:
        add_shapes_tables(
            sub=sub,
            dataset_specs=args.shapes_dataset,
            plot_meta=DEFAULT_PLOT_META,
            proc_map=DEFAULT_PROC_MAP,
            pdfdir=args.pdfdir,
            attach_pdf_resource=args.attach_pdf_resource,
            xunit_default=args.shapes_xunit,
            xname_default=args.shapes_xname,
            make_ratio=args.shapes_make_ratio,
            auto_signals=args.shapes_auto_signals,
            drop_zero_bins=(not args.shapes_keep_zero_bins),
        )

    # B) Postfit SR/SB
    if args.postfit_rootfile:
        add_postfit_tables(
            sub=sub,
            rootfile=args.postfit_rootfile,
            base=args.postfit_base,
            plot=args.postfit_plot,
            region_meta=DEFAULT_REGION_META,
            x_title=args.postfit_x_title,
            x_unit_in=args.postfit_x_unit_in,
            x_edge_scale=args.postfit_x_edge_scale,
            x_unit_out=args.postfit_x_unit_out,
            sig_scale_label=args.postfit_sig_scale_label,
            pdfdir=args.pdfdir,
            attach_pdf_resource=args.attach_pdf_resource,
            make_pull=args.postfit_make_pull,
        )

    # C) Limits
    if args.limits_spin0_json or args.limits_spin2_json:
        if not (args.limits_spin0_json and args.limits_spin2_json):
            raise RuntimeError("For limits tables, provide BOTH --limits_spin0_json and --limits_spin2_json.")
        add_limits_tables(
            sub=sub,
            spin0_json=args.limits_spin0_json,
            spin2_json=args.limits_spin2_json,
            fig_meta=DEFAULT_FIG_META_LIMITS,
            x_title=args.limits_x_title,
            x_unit=args.limits_x_unit,
            y_unit=args.limits_y_unit,
            pdfdir=args.pdfdir,
            attach_pdf_resource=args.attach_pdf_resource,
        )

    if (not args.shapes_dataset) and (not args.postfit_rootfile) and (not args.limits_spin0_json):
        raise RuntimeError(
            "No tables requested. Provide at least one of:\n"
            "  --shapes_dataset ...\n"
            "  --postfit_rootfile ...\n"
            "  --limits_spin0_json ... AND --limits_spin2_json ..."
        )

    os.makedirs(args.outdir, exist_ok=True)
    sub.create_files(args.outdir, remove_old=args.remove_old)
    print("Wrote:", os.path.join(args.outdir, "B2G-24-014-HEPDATA_submission.tar.gz"))


if __name__ == "__main__":
    main()

