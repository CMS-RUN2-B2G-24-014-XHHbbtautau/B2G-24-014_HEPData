#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import ctypes
import ROOT

from hepdata_lib import Submission, Table, Variable, Uncertainty


# Map ROOT object names -> column labels in HEPData
PROC_MAP = [
    ("data_hist", "Data"),
    ("bkg_VV", "VV"),
    ("bkg_WJets", "W+jets"),
    ("bkg_DY", "Drell–Yan"),
    ("bkg_ST", "Single top"),
    ("bkg_TT", "t#bar{t}"),
    ("bkg_total", "Total background"),
    ("sig_m2000_scaled", "Signal (mX=2000 GeV, scaled)"),
]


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
      CHANNEL|ROOTFILE|ROOTPREFIX|LOCATION|plot1:pdf1,plot2:pdf2
    """
    parts = spec.split("|")
    if len(parts) != 5:
        raise RuntimeError(
            "Bad --dataset spec. Expected 5 fields separated by '|': "
            "CHANNEL|ROOTFILE|ROOTPREFIX|LOCATION|plot:pdf,plot:pdf"
        )

    chan = parts[0].strip()
    rootfile = parts[1].strip()
    rootprefix = parts[2].strip().strip("/")
    location = parts[3].strip()

    plots_part = parts[4].strip()
    plot_pairs = []
    if plots_part:
        for item in plots_part.split(","):
            item = item.strip()
            if not item:
                continue
            if ":" not in item:
                raise RuntimeError("Plot entry must be plot:pdf. Got: '%s'" % item)
            plot, pdf = item.split(":", 1)
            plot_pairs.append((plot.strip().strip("/"), pdf.strip()))
    return chan, rootfile, rootprefix, location, plot_pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True, help="Output directory for ONE combined submission")
    ap.add_argument(
        "--dataset",
        action="append",
        required=True,
        help="Repeatable. Format: CHANNEL|ROOTFILE|ROOTPREFIX|LOCATION|plot:pdf,plot:pdf",
    )
    ap.add_argument("--pdfdir", default="", help="Directory where PDFs live")
    ap.add_argument("--attach_pdf_resource", action="store_true",
                    help="Bundle the full PDF into tarball (recommended).")
    ap.add_argument("--xunit", default="", help="Common x-axis unit (e.g. GeV)")
    ap.add_argument("--xname", default="", help="Common x-axis label (optional; default=plot name)")
    ap.add_argument("--make_ratio", action="store_true", help="Also create ratio tables if 'ratio' exists")
    args = ap.parse_args()

    ROOT.gROOT.SetBatch(True)

    sub = Submission()

    for spec in args.dataset:
        chan, rootfile, rootprefix, location, plot_pairs = parse_dataset_spec(spec)

        f = ROOT.TFile.Open(rootfile)
        if (not f) or f.IsZombie():
            raise RuntimeError("Could not open ROOT file: %s" % rootfile)

        top = autodetect_topdir(f)
        # build fullprefix robustly
        if rootprefix == top or rootprefix.startswith(top + "/"):
            fullprefix = rootprefix
        else:
            fullprefix = top + "/" + rootprefix

        for plot, pdfname in plot_pairs:
            plotdir = fullprefix + "/" + plot

            # Make table names UNIQUE across channels
            tname = "%s_%s" % (plot, chan)
            table = Table(tname)
            table.location = location

            # Attach PDF
            if args.pdfdir and pdfname:
                pdf_path = os.path.join(args.pdfdir, pdfname)
                if os.path.exists(pdf_path):
                    # Thumbnail/figure (may need ImageMagick convert)
                    try:
                        table.add_image(pdf_path)
                    except Exception as e:
                        print("[WARN] table.add_image failed for {}: {}".format(pdf_path, e))

                    # Bundle full PDF
                    if args.attach_pdf_resource:
                        table.add_additional_resource("Plot PDF", pdf_path, copy_file=True)
                else:
                    print("[WARN] PDF not found:", pdf_path)

            # Optional metadata
            meta = get_obj(f, plotdir + "/metadata", required=False)
            if meta:
                try:
                    table.description = meta.GetTitle()
                except Exception:
                    pass

            # X axis from data_hist binning
            h_data = get_obj(f, plotdir + "/data_hist")
            try:
                h_data.SetBinErrorOption(ROOT.TH1.kPoisson)
            except Exception:
                pass

            x_edges, _, _, _ = th1_to_binned_xy_poisson(h_data)

            xlab = args.xname if args.xname else plot
            xvar = Variable(xlab, is_independent=True, is_binned=True, units=args.xunit)
            xvar.values = x_edges
            table.add_variable(xvar)

            # Total bkg uncertainty (bin errors)
            total_unc = None
            h_unc = get_obj(f, plotdir + "/bkg_total_unc_hist", required=False)
            if h_unc:
                _, _, total_unc = th1_to_binned_xy_sym(h_unc)

            # Columns
            for objname, label in PROC_MAP:
                h = get_obj(f, plotdir + "/" + objname, required=False)
                if not h:
                    continue

                if objname == "data_hist":
                    _, yvals, elo, ehi = th1_to_binned_xy_poisson(h)
                    y = Variable("Data", is_independent=False, is_binned=False, units="events")
                    y.values = yvals

                    ustat = Uncertainty("stat", is_symmetric=False)
                    ustat.values = list(zip(elo, ehi))
                    y.add_uncertainty(ustat)

                    table.add_variable(y)
                    continue

                _, yvals, dyvals = th1_to_binned_xy_sym(h)
                y = Variable(label, is_independent=False, is_binned=False, units="events")
                y.values = yvals

                ustat = Uncertainty("stat", is_symmetric=True)
                ustat.values = dyvals
                y.add_uncertainty(ustat)

                if objname == "bkg_total" and total_unc is not None:
                    utot = Uncertainty("total", is_symmetric=True)
                    utot.values = total_unc
                    y.add_uncertainty(utot)

                table.add_variable(y)

            sub.add_table(table)

            # Optional ratio table
            if args.make_ratio:
                g_ratio = get_obj(f, plotdir + "/ratio", required=False)
                if g_ratio:
                    xr, yr, eyl, eyh = tgraph_to_xyey_asymm(g_ratio)

                    rtab = Table("%s_%s_ratio" % (plot, chan))
                    rtab.location = location + " (ratio panel)"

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
