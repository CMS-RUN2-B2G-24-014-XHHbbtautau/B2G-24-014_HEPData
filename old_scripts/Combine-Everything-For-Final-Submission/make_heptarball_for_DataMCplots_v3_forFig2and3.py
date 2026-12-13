#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import ctypes
import ROOT

from hepdata_lib import Submission, Table, Variable, Uncertainty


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


# -----------------------------
# 1) Process labels (HEPData/MathJax-friendly)
# -----------------------------
PROC_MAP = [
    ("data_hist", "Data"),
    ("bkg_VV", "VV"),
    ("bkg_WJets", "W+jets"),
    ("bkg_DY", "Drell--Yan"),
    ("bkg_ST", r"$t$"),
    ("bkg_TT", r"$t\bar{t}$"),
    ("bkg_total", "Total background"),
    # NOTE: remove the stray ')' you had at the end of this label
    ("sig_m2000_scaled", r"2 TeV spin-0, $\sigma(X\to HH)=0.1~\mathrm{pb}$"),
]

# -----------------------------
# 2) Custom per-plot metadata mapping
# -----------------------------
PLOT_META = {
    ("tt", "fastmtt_mass"): {
        "name": "Figure 2a",
        "xname": r"$M_{H(\tau\tau)}$",
        "xunit": "GeV",
        "location": "Data from Figure 2 (left)",
        "pdf": "Figure_002-a.pdf",
        "description": r"""Distribution of the invariant mass of the di-$\tau$ system, reconstructed with the FastMTT algorithm, after the full event selection in the $\tau_{\mathrm{h}}\tau_{\mathrm{h}}$ channel. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where an solid black arrow is placed for those bins where the ratio exceeds the axis range.
""".strip(),
    },
    ("lt", "fastmtt_mass"): {
        "name": "Figure 2b",
        "xname": r"$M_{H(\tau\tau)}$",
        "xunit": "GeV",
        "location": "Data from Figure 2 (right)",
        "pdf": "Figure_002-b.pdf",
        "description": r"""Distribution of the invariant mass of the di-$\tau$ system, reconstructed with the FastMTT algorithm, after the full event selection in the $\ell\tau_{\mathrm{h}}$ channel. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where an solid black arrow is placed for those bins where the ratio exceeds the axis range.
""".strip(),
    },
    ("tt", "fatjet_pnetmass_nominal"): {
        "name": "Figure 3a",
        "xname": r"$M_{H(b\bar{b})}$",
        "xunit": "GeV",
        "location": "Data from Figure 3 (left)",
        "pdf": "Figure_003-a.pdf",
        "description": r"""Distribution of $M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})}$ obtained from the leading AK8 jet in the event after the full event selection for the $\tau_{\mathrm{h}}\tau_{\mathrm{h}}$ channel. The signal-enriched region (SR) is defined as $100 < M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})} < 150\ \mathrm{GeV}$. The sideband (SB) is immediately adjacent to the SR, on either side. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where an solid black arrow is placed for those bins where the ratio exceeds the axis range.
""".strip(),
    },
    ("lt", "fatjet_pnetmass_nominal"): {
        "name": "Figure 3b",
        "xname": r"$M_{H(b\bar{b})}$",
        "xunit": "GeV",
        "location": "Data from Figure 3 (right)",
        "pdf": "Figure_003-b.pdf",
        "description": r"""Distribution of $M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})}$ obtained from the leading AK8 jet in the event after the full event selection for the $\ell\tau_{\mathrm{h}}$ channel. The signal-enriched region (SR) is defined as $100 < M_{\mathrm{H}(\mathrm{b}\bar{\mathrm{b}})} < 150\ \mathrm{GeV}$. The sideband (SB) is immediately adjacent to the SR, on either side. The data (solid circles) are compared to the background simulation (filled histograms), where the gray bands represent the total background uncertainty, obtained from the post-fit values of the dominant systematic uncertainties and the statistical uncertainties in the simulated samples. $X\to HH$ signal simulation (solid red line) is overlaid and normalized to $\sigma(X\to HH)=0.1~\mathrm{pb}$ for illustration. The ratio between the data and the total expected background contribution is shown in the lower panel, where an solid black arrow is placed for those bins where the ratio exceeds the axis range.
""".strip(),
    },
}


def autodetect_topdir(root_file):
    keys = root_file.GetListOfKeys()
    if keys and keys.GetSize() == 1:
        return keys.At(0).GetName()
    names = []
    if keys:
        for i in range(keys.GetSize()):
            names.append(keys.At(i).GetName())
    raise RuntimeError("Ambiguous top-level keys (expected 1): %s" % ", ".join(names))


def get_obj(root_file, path, required=True):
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


def th1_to_binned_xy_sym(h):
    nb = h.GetNbinsX()
    ax = h.GetXaxis()
    x_edges, y, dy = [], [], []
    for i in range(1, nb + 1):
        lo = float(ax.GetBinLowEdge(i))
        hi = float(ax.GetBinUpEdge(i))
        x_edges.append((lo, hi))
        y.append(float(h.GetBinContent(i)))
        dy.append(float(h.GetBinError(i)))
    return x_edges, y, dy


def th1_to_binned_xy_poisson(h):
    nb = h.GetNbinsX()
    ax = h.GetXaxis()
    x_edges, y, elo, ehi = [], [], [], []
    for i in range(1, nb + 1):
        lo = float(ax.GetBinLowEdge(i))
        hi = float(ax.GetBinUpEdge(i))
        x_edges.append((lo, hi))
        yi = float(h.GetBinContent(i))
        y.append(yi)

        if hasattr(h, "GetBinErrorLow") and hasattr(h, "GetBinErrorUp"):
            elo.append(float(h.GetBinErrorLow(i)))
            ehi.append(float(h.GetBinErrorUp(i)))
        else:
            e = float(h.GetBinError(i))
            elo.append(e)
            ehi.append(e)

    return x_edges, y, elo, ehi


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


def parse_dataset_spec(spec):
    """
    Format:
      ROOTFILE|ROOTPREFIX
    Example:
      hepdata_input_hadd.root|PlotsBeforeFR_HepData_Dec_27_25/Run2
    """
    parts = spec.split("|")
    if len(parts) != 2:
        raise RuntimeError("Bad --dataset spec. Expected 2 fields separated by '|': ROOTFILE|ROOTPREFIX")
    rootfile = parts[0].strip()
    rootprefix = parts[1].strip().strip("/")
    return rootfile, rootprefix


def resolve_fullprefix(f, rootprefix):
    top = autodetect_topdir(f)
    if rootprefix == top or rootprefix.startswith(top + "/"):
        return rootprefix
    return top + "/" + rootprefix


def attach_pdf(table, pdfdir, pdfname, attach_pdf_resource):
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True, help="Output directory for ONE combined submission")
    ap.add_argument("--dataset", action="append", required=True,
                    help="Repeatable. Format: ROOTFILE|ROOTPREFIX")
    ap.add_argument("--pdfdir", default="", help="Directory where PDFs live")
    ap.add_argument("--attach_pdf_resource", action="store_true",
                    help="Bundle the full PDF into tarball (recommended).")
    ap.add_argument("--xunit", default="GeV", help="Common x-axis unit (e.g. GeV)")
    ap.add_argument("--xname", default="", help="Common x-axis label (optional; default=plot name)")
    ap.add_argument("--make_ratio", action="store_true", help="Also create ratio tables if 'ratio' exists")
    args = ap.parse_args()

    ROOT.gROOT.SetBatch(True)
    sub = Submission()

    for spec in args.dataset:
        rootfile, rootprefix = parse_dataset_spec(spec)

        f = ROOT.TFile.Open(rootfile)
        if (not f) or f.IsZombie():
            raise RuntimeError("Could not open ROOT file: %s" % rootfile)

        fullprefix = resolve_fullprefix(f, rootprefix)

        for (chan, plot), meta in PLOT_META.items():
            plotdir = f"{fullprefix}/{chan}/{plot}"

            table_name = meta["name"]
            location = meta.get("location", "")
            description = meta.get("description", "")
            pdfname = meta.get("pdf", "")

            table = Table(table_name)
            table.location = location
            if description:
                table.description = description

            attach_pdf(table, args.pdfdir, pdfname, args.attach_pdf_resource)

            # Read binning from data_hist
            h_data = get_obj(f, plotdir + "/data_hist", required=True)
            try:
                h_data.SetBinErrorOption(ROOT.TH1.kPoisson)
            except Exception:
                pass

            x_edges, _, _, _ = th1_to_binned_xy_poisson(h_data)

            xlab = meta.get("xname") or (args.xname if args.xname else plot)
            xunit = meta.get("xunit") or args.xunit

            # Total bkg uncertainty (bin errors)
            total_unc = None
            h_unc = get_obj(f, plotdir + "/bkg_total_unc_hist", required=False)
            if h_unc:
                _, _, total_unc = th1_to_binned_xy_sym(h_unc)

            # Collect columns first
            columns = {}
            for objname, label in PROC_MAP:
                h = get_obj(f, plotdir + "/" + objname, required=False)
                if not h:
                    continue

                if objname == "data_hist":
                    _, yvals, elo, ehi = th1_to_binned_xy_poisson(h)
                    columns[objname] = {
                        "label": "Data",
                        "values": yvals,
                        "unc": list(zip(elo, ehi)),
                        "unc_name": "Poisson errors",
                        "unc_asymm": True,
                    }
                    continue

                # MC values only
                _, yvals, _ = th1_to_binned_xy_sym(h)
                col = {"label": label, "values": yvals}

                # Only total background gets the total uncertainty band
                if objname == "bkg_total" and total_unc is not None:
                    col["unc"] = total_unc
                    col["unc_name"] = "total uncertainty"
                    col["unc_asymm"] = False

                columns[objname] = col

            # Drop all-zero bins (across all available columns)
            x_edges2, columns2, kept = drop_all_zero_bins(x_edges, columns, tol=0.0)
            if len(x_edges2) == 0:
                print(f"[WARN] All bins are zero for {chan}/{plot}. Skipping table {table_name}.")
                continue

            # Add independent variable ONCE (filtered)
            xvar = Variable(xlab, is_independent=True, is_binned=True, units=xunit)
            xvar.values = x_edges2
            table.add_variable(xvar)

            # Write columns in PROC_MAP order
            for objname, _label in PROC_MAP:
                if objname not in columns2:
                    continue
                col = columns2[objname]

                y = Variable(col["label"], is_independent=False, is_binned=False, units="events")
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

            # Optional ratio table (unchanged)
            if args.make_ratio:
                g_ratio = get_obj(f, plotdir + "/ratio", required=False)
                if g_ratio:
                    xr, yr, eyl, eyh = tgraph_to_xyey_asymm(g_ratio)

                    rtab = Table(f"{table_name}_ratio")
                    rtab.location = (location + " (ratio panel)").strip()

                    xrr = Variable(xlab, is_independent=True, is_binned=False, units=args.xunit)
                    xrr.values = xr
                    rtab.add_variable(xrr)

                    yrr = Variable("Data/Bkg", is_independent=False, is_binned=False, units="")
                    yrr.values = yr

                    u = Uncertainty("stat", is_symmetric=False)
                    u.values = list(zip(eyl, eyh))
                    yrr.add_uncertainty(u)

                    rtab.add_variable(yrr)
                    sub.add_table(rtab)

        f.Close()

    os.makedirs(args.outdir, exist_ok=True)
    sub.create_files(args.outdir)
    print("Wrote:", os.path.join(args.outdir, "submission.tar.gz"))


if __name__ == "__main__":
    main()
