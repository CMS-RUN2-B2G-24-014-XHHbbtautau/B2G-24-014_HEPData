#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import json
import argparse

from hepdata_lib import Submission, Table, Variable, Uncertainty


# -----------------------------
# Per-figure metadata (EDIT ME)
# -----------------------------
FIG_META = {
    "spin0": {
        "table_name": "Figure 5a",
        "location": "Data from Figure 5 (left)",  # TODO: edit
        "description": r"""Expected and observed upper limits at 95% CL on the production cross section of resonant HH production for a spin-0 narrow resonance. This calculation assumes SM branching fractions of the H boson as discussed in Sec.1. The observed limits are higher than the expected limits for mass points above 2.5 TeV, primarily because of the excess of events visible in the highest bin of Fig.4 (left).""".strip(),
        "pdf": "Figure_005-a.pdf",  # TODO: set "" to skip
    },
    "spin2": {
        "table_name": "Figure 5b",
        "location": "Data from Figure 5 (right)",  # TODO: edit
        "description": r"""
Expected and observed upper limits at 95% CL on the production cross section of resonant HH production for a spin-2 narrow resonance. This calculation assumes SM branching fractions of the H boson as discussed in Sec.1. The observed limits are higher than the expected limits for mass points above 2.5 TeV, primarily because of the excess of events visible in the highest bin of Fig.4 (left).""".strip(),
        "pdf": "Figure_005-b.pdf",  # TODO: set "" to skip
    },
}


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


def load_limits_json(json_path):
    """
    Expected JSON format:
      {
        "1.0": {"exp-2":..., "exp-1":..., "exp0":..., "exp+1":..., "exp+2":..., "obs":...},
        ...
      }
    where the keys are mass points (typically in TeV if your plot is TeV).
    """
    with open(json_path, "r") as f:
        d = json.load(f)

    rows = []
    for k, v in d.items():
        try:
            mx = float(k)
        except Exception:
            # If someone stores mass as "m1000" or similar, you can extend parsing here
            raise RuntimeError(f"Mass key '{k}' is not a float. Please convert keys to numeric strings.")

        # Require at least exp0; others optional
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


def build_limits_table(sub, json_path, fig_key, x_title, x_unit, y_title, y_unit,
                      pdfdir="", attach_pdf_resource=False):
    meta = FIG_META[fig_key]
    rows = load_limits_json(json_path)  # returns sorted list of dicts

    tab = Table(meta["table_name"])
    tab.location = meta["location"]
    if meta.get("description"):
        tab.description = meta["description"]

    attach_pdf(tab, pdfdir, meta.get("pdf", ""), attach_pdf_resource)

    # Independent: mX
    x = Variable(x_title, is_independent=True, is_binned=False, units=x_unit)
    x.values = [r["mx"] for r in rows]
    tab.add_variable(x)

    # Observed (no uncertainties)
    obs_vals = [r.get("obs") for r in rows]
    if not all(v is None for v in obs_vals):
        yobs = Variable(f"Observed exclusion limit", is_independent=False, is_binned=False, units=y_unit)
        yobs.values = obs_vals
        tab.add_variable(yobs)

    # Expected with 1σ and 2σ as uncertainties (this gives the “nice” HEPData rendering)
    exp0 = [r["exp0"] for r in rows]
    yexp = Variable(f"Expected exclusion limit", is_independent=False, is_binned=False, units=y_unit)
    yexp.values = exp0

    # Build asymmetric deltas if the inputs exist
    exp_m1 = [r.get("exp-1") for r in rows]
    exp_p1 = [r.get("exp+1") for r in rows]
    exp_m2 = [r.get("exp-2") for r in rows]
    exp_p2 = [r.get("exp+2") for r in rows]

    # 1 sigma
    if (not all(v is None for v in exp_m1)) and (not all(v is None for v in exp_p1)):
        dm1 = [(e0 - em1) if (em1 is not None) else None for e0, em1 in zip(exp0, exp_m1)]
        dp1 = [(ep1 - e0) if (ep1 is not None) else None for e0, ep1 in zip(exp0, exp_p1)]
        u1 = Uncertainty("1σ", is_symmetric=False)
        u1.values = list(zip(dm1, dp1))
        yexp.add_uncertainty(u1)

    # 2 sigma
    if (not all(v is None for v in exp_m2)) and (not all(v is None for v in exp_p2)):
        dm2 = [(e0 - em2) if (em2 is not None) else None for e0, em2 in zip(exp0, exp_m2)]
        dp2 = [(ep2 - e0) if (ep2 is not None) else None for e0, ep2 in zip(exp0, exp_p2)]
        u2 = Uncertainty("2σ", is_symmetric=False)
        u2.values = list(zip(dm2, dp2))
        yexp.add_uncertainty(u2)

    tab.add_variable(yexp)
    sub.add_table(tab)


def main():
    ap = argparse.ArgumentParser()

    ap.add_argument("--outdir", required=True, help="Output dir containing submission.tar.gz")
    ap.add_argument("--spin0_json", required=True, help="Combine summary JSON for spin-0 (Figure_005-a)")
    ap.add_argument("--spin2_json", required=True, help="Combine summary JSON for spin-2 (Figure_005-b)")

    # Axis titles/units (placeholders you can set globally)
    ap.add_argument("--x_title", default=r"$M_{X}$", help="X-axis title (MathJax-safe)")
    ap.add_argument("--x_unit",  default="TeV",      help="X-axis unit (TeV or GeV)")
    ap.add_argument("--y_title", default=r"$\sigma(X\to HH)$", help="Y-axis label (no units)")
    ap.add_argument("--y_unit",  default="fb",       help="Y-axis unit (EDIT if your plot uses pb or fb)")

    # Optional PDF attachments
    ap.add_argument("--pdfdir", default="", help="Directory containing Figure_005-a.pdf and Figure_005-b.pdf")
    ap.add_argument("--attach_pdf_resource", action="store_true",
                    help="Bundle full PDFs into tarball (recommended).")

    args = ap.parse_args()

    sub = Submission()

    build_limits_table(
        sub,
        json_path=args.spin0_json,
        fig_key="spin0",
        x_title=args.x_title, x_unit=args.x_unit,
        y_title=args.y_title, y_unit=args.y_unit,
        pdfdir=args.pdfdir,
        attach_pdf_resource=args.attach_pdf_resource
    )

    build_limits_table(
        sub,
        json_path=args.spin2_json,
        fig_key="spin2",
        x_title=args.x_title, x_unit=args.x_unit,
        y_title=args.y_title, y_unit=args.y_unit,
        pdfdir=args.pdfdir,
        attach_pdf_resource=args.attach_pdf_resource
    )

    os.makedirs(args.outdir, exist_ok=True)
    sub.create_files(args.outdir, remove_old=True)

    print("Wrote:", os.path.join(args.outdir, "submission.tar.gz"))


if __name__ == "__main__":
    main()
