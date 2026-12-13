#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import argparse
import ctypes
import ROOT

from hepdata_lib import Submission, Table, Variable, Uncertainty


# ROOT object names -> HEPData column labels
PROC_MAP = [
    ("data_hist", "Data"),
    ("bkg_VV", "VV"),
    ("bkg_WJets", "W+jets"),
    ("bkg_DY", "Drell–Yan"),
    ("bkg_ST", "Single top"),
    ("bkg_TT", "t#bar{t}"),
    ("bkg_total", "Total background"),
    ("sig_m2000_scaled", "Signal (mX=2000 GeV, scaled)"),
    # add more if you store them:
    # ("sig_m3000_scaled", "Signal (mX=3000 GeV, scaled)"),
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
        print("\n[DEBUG] Missing object:", path)
        d = root_file.Get(parent)
        print("[DEBUG] Parent dir:", parent, "->", "FOUND" if d else "NOT FOUND")
        if d and hasattr(d, "GetListOfKeys"):
            print("[DEBUG] Keys in parent:")
            for k in d.GetListOfKeys():
                print("   ", k.GetName(), k.GetClassName())
        raise RuntimeError("Missing object: %s" % path)
    return None


def is_dir(obj):
    return obj and hasattr(obj, "GetListOfKeys")


def resolve_plotdir(f, base_full, channel, plot):
    """
    Try a few common directory layouts.
    Returns the directory path that exists.
    """
    plot = plot.strip("/")
    candidates = [
        # layout: <base>/<channel>/<plot>/...
        base_full + "/" + channel + "/" + plot,
        # layout: file already channel-specific, so <base>/<plot>/...
        base_full + "/" + plot,
    ]
    for c in candidates:
        o = f.Get(c)
        if is_dir(o):
            return c

    # helpful debug
    print("\n[DEBUG] Could not resolve plotdir for channel=%s plot=%s" % (channel, plot))
    print("[DEBUG] Tried:")
    for c in candidates:
        print("   ", c)
    raise RuntimeError("No valid plot directory found for %s/%s" % (channel, plot))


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


def build_tables_for_channel(sub, f, channel, base_full, plots, xname, xunit, make_ratio):
    for plot in plots:
        plotdir = resolve_plotdir(f, base_full, channel, plot)

        tab_name = "%s_%s" % (channel, plot)  # unique inside submission
        table = Table(tab_name)
        table.location = "Run-2, %s channel" % channel

        # Optional metadata
        meta = get_obj(f, plotdir + "/metadata", required=False)
        if meta:
            try:
                table.description = meta.GetTitle()
            except Exception:
                pass

        # Binning from data
        h_data = get_obj(f, plotdir + "/data_hist")

        # Ensure Poisson option if possible (for GetBinErrorLow/Up)
        try:
            h_data.SetBinErrorOption(ROOT.TH1.kPoisson)
        except Exception:
            pass

        x_edges, _, _, _ = th1_to_binned_xy_poisson(h_data)

        xlab = xname if xname else plot
        xvar = Variable(xlab, is_independent=True, is_binned=True, units=xunit)
        xvar.values = x_edges
        table.add_variable(xvar)

        # total background uncertainty band (optional)
        total_unc = None
        h_unc = get_obj(f, plotdir + "/bkg_total_unc_hist", required=False)
        if h_unc:
            _, _, total_unc = th1_to_binned_xy_sym(h_unc)

        # Add data/bkgs/signal
        for objname, label in PROC_MAP:
            h = get_obj(f, plotdir + "/" + objname, required=False)
            if not h:
                continue

            if objname == "data_hist":
                _, yvals, elo, ehi = th1_to_binned_xy_poisson(h)
                y = Variable(label, is_independent=False, is_binned=False, units="events")
                y.values = yvals

                ustat = Uncertainty("stat", is_symmetric=False)
                ustat.values = list(zip(elo, ehi))
                y.add_uncertainty(ustat)

                table.add_variable(y)
                continue

            # MC: symmetric stat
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
        if make_ratio:
            g_ratio = get_obj(f, plotdir + "/ratio", required=False)
            if g_ratio:
                xr, yr, eyl, eyh = tgraph_to_xyey_asymm(g_ratio)

                rtab = Table("%s_%s_ratio" % (channel, plot))
                rtab.location = "Run-2, %s channel (ratio panel)" % channel

                xrr = Variable(xlab, is_independent=True, is_binned=False, units=xunit)
                xrr.values = xr
                rtab.add_variable(xrr)

                yrr = Variable("Data/Bkg", is_independent=False, is_binned=False, units="")
                yrr.values = yr

                u = Uncertainty("stat", is_symmetric=False)
                u.values = list(zip(eyl, eyh))
                yrr.add_uncertainty(u)

                rtab.add_variable(yrr)
                sub.add_table(rtab)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rootfile_tt", required=True, help="ROOT file for tt channel.")
    ap.add_argument("--rootfile_lt", required=True, help="ROOT file for lt channel.")
    ap.add_argument("--outdir", required=True, help="Output directory for HEPData submission files.")
    ap.add_argument(
        "--rootprefix_base",
        required=True,
        help="Base directory under the file topdir, e.g. 'Run2' (or 'TopDir/Run2').",
    )
    ap.add_argument("--plots", nargs="+", required=True, help="Plot dirs, e.g. MX (or multiple).")
    ap.add_argument("--xunit", default="", help="x-axis unit for ALL plots (e.g. GeV).")
    ap.add_argument("--xname", default="", help="x-axis label for ALL plots (defaults to plot name).")
    ap.add_argument("--make_ratio", action="store_true", help="Also build ratio tables from 'ratio' graph.")
    ap.add_argument("--attach_inputs", action="store_true", help="Attach both ROOT files to tarball as resources.")
    args = ap.parse_args()

    ROOT.gROOT.SetBatch(True)

    f_tt = ROOT.TFile.Open(args.rootfile_tt)
    if (not f_tt) or f_tt.IsZombie():
        raise RuntimeError("Could not open tt ROOT file: %s" % args.rootfile_tt)

    f_lt = ROOT.TFile.Open(args.rootfile_lt)
    if (not f_lt) or f_lt.IsZombie():
        raise RuntimeError("Could not open lt ROOT file: %s" % args.rootfile_lt)

    sub = Submission()

    if args.attach_inputs:
        sub.add_additional_resource("Input ROOT file (tt)", args.rootfile_tt, copy_file=True)
        sub.add_additional_resource("Input ROOT file (lt)", args.rootfile_lt, copy_file=True)

    # Resolve base_full per file (because topdir can differ)
    def base_full_for_file(f):
        top = autodetect_topdir(f)
        base = args.rootprefix_base.strip("/")
        if base == top or base.startswith(top + "/"):
            return base
        return top + "/" + base

    base_tt = base_full_for_file(f_tt)
    base_lt = base_full_for_file(f_lt)

    build_tables_for_channel(
        sub=sub,
        f=f_tt,
        channel="tt",
        base_full=base_tt,
        plots=args.plots,
        xname=args.xname,
        xunit=args.xunit,
        make_ratio=args.make_ratio,
    )

    build_tables_for_channel(
        sub=sub,
        f=f_lt,
        channel="lt",
        base_full=base_lt,
        plots=args.plots,
        xname=args.xname,
        xunit=args.xunit,
        make_ratio=args.make_ratio,
    )

    os.makedirs(args.outdir, exist_ok=True)
    sub.create_files(args.outdir)
    print("Wrote:", os.path.join(args.outdir, "submission.tar.gz"))


if __name__ == "__main__":
    main()

