#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Create a HEPData submission tarball from a ROOT file that contains TH1 objects
in a directory structure like:

<topdir>/Run2/tt/<plotname>/{data_hist, bkg_*, bkg_total, bkg_total_unc_hist, sig_* , ratio}

Key features:
  - Uses hepdata_lib for Submission/Table/Variable/Uncertainty + tarball creation
  - Reads ROOT objects via ROOT.TFile.Get() (robust for TDirectoryFile structures)
  - DATA gets Poisson (Garwood) asymmetric errors using GetBinErrorLow/Up if available
  - MC gets symmetric stat errors from GetBinError()
  - Total background also gets an extra symmetric "total" uncertainty from bkg_total_unc_hist (bin errors)
  - Optional ratio table from TGraphAsymmErrors named "ratio"
"""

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
    # Add more signals here if you store them:
    # ("sig_m1000_scaled", "Signal (mX=1000 GeV, scaled)"),
    # ("sig_m3000_scaled", "Signal (mX=3000 GeV, scaled)"),
]


def autodetect_topdir(root_file):
    """If the file has exactly one top-level key (a TDirectory), return its name."""
    keys = root_file.GetListOfKeys()
    if keys and keys.GetSize() == 1:
        return keys.At(0).GetName()
    # If multiple, we don't guess silently.
    names = []
    if keys:
        for i in range(keys.GetSize()):
            names.append(keys.At(i).GetName())
    raise RuntimeError("Ambiguous top-level keys (expected 1): %s" % ", ".join(names))


def get_obj(root_file, path, required=True):
    """Robust ROOT Get with helpful debug if missing."""
    obj = root_file.Get(path)
    if obj:
        return obj

    if required:
        parent = "/".join(path.split("/")[:-1])
        leaf = path.split("/")[-1]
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
    """Return (x_edges[(low,high)], y[], dy_sym[]) from TH1."""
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
    """
    Return (x_edges[(low,high)], y[], err_low[], err_high[]) for DATA.
    Requires TH1::GetBinErrorLow/Up to exist (it does when kPoisson is set).
    """
    nb = h.GetNbinsX()
    ax = h.GetXaxis()
    x_edges, y, elo, ehi = [], [], [], []
    for i in range(1, nb + 1):
        lo = float(ax.GetBinLowEdge(i))
        hi = float(ax.GetBinUpEdge(i))
        x_edges.append((lo, hi))
        yi = float(h.GetBinContent(i))
        y.append(yi)

        # Use Poisson/Garwood if available; else fall back to symmetric
        if hasattr(h, "GetBinErrorLow") and hasattr(h, "GetBinErrorUp"):
            elo.append(float(h.GetBinErrorLow(i)))
            ehi.append(float(h.GetBinErrorUp(i)))
        else:
            # fallback
            e = float(h.GetBinError(i))
            elo.append(e)
            ehi.append(e)

    return x_edges, y, elo, ehi


def tgraph_to_xyey_asymm(g):
    """Return (x[], y[], eyl[], eyh[]) from (TGraphAsymmErrors) ratio."""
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rootfile", required=True, help="Input ROOT file containing TH1/TGraph objects.")
    ap.add_argument("--outdir", required=True, help="Output directory for HEPData submission files.")
    ap.add_argument(
        "--rootprefix",
        required=True,
        help="Directory under the topdir, e.g. 'Run2/tt' OR 'TopDir/Run2/tt'.",
    )
    ap.add_argument(
        "--plots",
        nargs="+",
        required=True,
        help="Plot directories under rootprefix, e.g. fastmtt_mass fatjet_pnetmass_nominal",
    )
    ap.add_argument("--xunit", default="", help="x-axis unit for ALL plots (e.g. GeV).")
    ap.add_argument("--xname", default="", help="x-axis label for ALL plots (defaults to plot name).")
    ap.add_argument("--make_ratio", action="store_true", help="Also create a separate ratio table from TGraph 'ratio'.")
    args = ap.parse_args()

    ROOT.gROOT.SetBatch(True)
    f = ROOT.TFile.Open(args.rootfile)
    if (not f) or f.IsZombie():
        raise RuntimeError("Could not open ROOT file: %s" % args.rootfile)

    # Build a robust full prefix:
    # If user passed "Run2/tt", we automatically prepend the single topdir.
    # If user passed "TopDir/Run2/tt", we keep it.
    top = autodetect_topdir(f)
    rp = args.rootprefix.strip("/")

    if rp == top or rp.startswith(top + "/"):
        fullprefix = rp
    else:
        fullprefix = top + "/" + rp

    sub = Submission()

    for plot in args.plots:
        plot = plot.strip("/")
        plotdir = fullprefix + "/" + plot

        # ---- main table ----
        table = Table(plot)
        table.location = "Run-2, tt channel"

        # Optional metadata TNamed
        meta = get_obj(f, plotdir + "/metadata", required=False)
        if meta:
            try:
                table.description = meta.GetTitle()
            except Exception:
                pass

        # Define binning from data_hist
        h_data = get_obj(f, plotdir + "/data_hist")
        # Ensure the histogram is Poisson in case it wasn't stored that way
        try:
            h_data.SetBinErrorOption(ROOT.TH1.kPoisson)
        except Exception:
            pass

        x_edges, _, _, _ = th1_to_binned_xy_poisson(h_data)

        xlab = args.xname if args.xname else plot
        xvar = Variable(xlab, is_independent=True, is_binned=True, units=args.xunit)
        xvar.values = x_edges
        table.add_variable(xvar)

        # Total bkg uncertainty (stat+syst) stored as bin errors in this hist
        total_unc = None
        h_unc = get_obj(f, plotdir + "/bkg_total_unc_hist", required=False)
        if h_unc:
            _, _, total_unc = th1_to_binned_xy_sym(h_unc)

        # Add columns (data + bkgs + signal)
        for objname, label in PROC_MAP:
            h = get_obj(f, plotdir + "/" + objname, required=False)
            if not h:
                continue

            # DATA: Poisson asymmetric
            if objname == "data_hist":
                _, yvals, elo, ehi = th1_to_binned_xy_poisson(h)
                y = Variable(label, is_independent=False, is_binned=False, units="events")
                y.values = yvals

                ustat = Uncertainty("stat", is_symmetric=False)
                ustat.values = list(zip(elo, ehi))  # [(low, high), ...]
                y.add_uncertainty(ustat)

                table.add_variable(y)
                continue

            # MC / others: symmetric stat
            _, yvals, dyvals = th1_to_binned_xy_sym(h)
            y = Variable(label, is_independent=False, is_binned=False, units="events")
            y.values = yvals

            ustat = Uncertainty("stat", is_symmetric=True)
            ustat.values = dyvals
            y.add_uncertainty(ustat)

            # Add total uncertainty band for total background if available
            if objname == "bkg_total" and total_unc is not None:
                utot = Uncertainty("total", is_symmetric=True)
                utot.values = total_unc
                y.add_uncertainty(utot)

            table.add_variable(y)

        sub.add_table(table)

        # ---- optional ratio table (Data/Bkg) ----
        if args.make_ratio:
            g_ratio = get_obj(f, plotdir + "/ratio", required=False)
            if g_ratio:
                xr, yr, eyl, eyh = tgraph_to_xyey_asymm(g_ratio)

                rtab = Table(plot + "_ratio")
                rtab.location = "Run-2, tt channel (ratio panel)"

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

    os.makedirs(args.outdir, exist_ok=True)
    sub.create_files(args.outdir)
    print("Wrote:", os.path.join(args.outdir, "submission.tar.gz"))


if __name__ == "__main__":
    main()

