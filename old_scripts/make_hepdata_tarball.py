#!/usr/bin/env python3
import os
import argparse
import ROOT
import ctypes

from hepdata_lib import Submission, Table, Variable, Uncertainty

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

def th1_to_binned_xy(h):
    nb = h.GetNbinsX()
    ax = h.GetXaxis()
    x_edges = []
    y = []
    dy = []
    for i in range(1, nb + 1):
        lo = float(ax.GetBinLowEdge(i))
        hi = float(ax.GetBinUpEdge(i))
        x_edges.append((lo, hi))
        y.append(float(h.GetBinContent(i)))
        dy.append(float(h.GetBinError(i)))
    return x_edges, y, dy

def tgraph_to_xyey_asymm(g):
    n = g.GetN()
    x, y, eyl, eyh = [], [], [], []

    for i in range(n):
        xi = ctypes.c_double(0.0)
        yi = ctypes.c_double(0.0)
        g.GetPoint(i, xi, yi)

        x.append(float(xi.value))
        y.append(float(yi.value))

        # TGraphAsymmErrors case
        if hasattr(g, "GetErrorYlow") and hasattr(g, "GetErrorYhigh"):
            eyl.append(float(g.GetErrorYlow(i)))
            eyh.append(float(g.GetErrorYhigh(i)))
        else:
            # fallback: no y-errors
            eyl.append(0.0)
            eyh.append(0.0)

    return x, y, eyl, eyh

def get_obj(f, path, required=True):
    obj = f.Get(path)
    if (not obj) and required:
        raise RuntimeError("Missing object: %s" % path)
    return obj

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rootfile", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--rootprefix", required=True,
                    help="e.g. PlotsBeforeFR_HEPData_Dec_27_25/Run2/tt")
    ap.add_argument("--plots", nargs="+", required=True,
                    help="e.g. fastmtt_mass fatjet_pnetmass_nominal")
    ap.add_argument("--xname", default="Observable", help="x-axis label")
    ap.add_argument("--xunit", default="", help="x-axis unit (e.g. GeV)")
    ap.add_argument("--make_ratio", action="store_true")
    args = ap.parse_args()

    ROOT.gROOT.SetBatch(True)
    f = ROOT.TFile.Open(args.rootfile)
    if (not f) or f.IsZombie():
        raise RuntimeError("Could not open ROOT file: %s" % args.rootfile)

    sub = Submission()

    for plot in args.plots:
        plotdir = args.rootprefix.strip("/") + "/" + plot.strip("/")

        # --- main table ---
        table = Table(plot)
        table.location = "Run-2, tt channel"

        # optional metadata
        meta = get_obj(f, plotdir + "/metadata", required=False)
        if meta:
            try:
                table.description = meta.GetTitle()
            except Exception:
                pass

        # Define x from data_hist binning
        h_data = get_obj(f, plotdir + "/data_hist")
        x_edges, _, _ = th1_to_binned_xy(h_data)

        x = Variable(args.xname if args.xname else plot, is_independent=True, is_binned=True, units=args.xunit)
        x.values = x_edges
        table.add_variable(x)

        # total uncertainty (stat+syst) from bkg_total_unc_hist
        total_unc = None
        h_unc = get_obj(f, plotdir + "/bkg_total_unc_hist", required=False)
        if h_unc:
            _, _, total_unc = th1_to_binned_xy(h_unc)

        # Add processes
        for objname, label in PROC_MAP:
            h = get_obj(f, plotdir + "/" + objname, required=False)
            if not h:
                continue

            _, yvals, dyvals = th1_to_binned_xy(h)
            y = Variable(label, is_independent=False, is_binned=False, units="events")
            y.values = yvals

            # stat
            ustat = Uncertainty("stat", is_symmetric=True)
            ustat.values = dyvals
            y.add_uncertainty(ustat)

            # total on total bkg
            if (objname == "bkg_total") and (total_unc is not None):
                utot = Uncertainty("total", is_symmetric=True)
                utot.values = total_unc
                y.add_uncertainty(utot)

            table.add_variable(y)

        sub.add_table(table)

        # --- optional ratio table ---
        if args.make_ratio:
            g_ratio = get_obj(f, plotdir + "/ratio", required=False)
            if g_ratio:
                xr, yr, eyl, eyh = tgraph_to_xyey_asymm(g_ratio)

                rtab = Table(plot + "_ratio")
                rtab.location = "Run-2, tt channel (ratio panel)"

                xrr = Variable(args.xname if args.xname else plot, is_independent=True, is_binned=False, units=args.xunit)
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
    sub.create_files(args.outdir)  # writes YAML + submission.tar.gz (official) 
    print("Wrote:", os.path.join(args.outdir, "submission.tar.gz"))

if __name__ == "__main__":
    main()
