python3 - <<'PY'
import ROOT

fname = "hepdata_inputs_tt.root"
f = ROOT.TFile.Open(fname)
print("Opened:", fname)

# print top-level keys
print("\nTop-level keys:")
for k in f.GetListOfKeys():
    print("  ", k.GetName(), k.GetClassName())

# try to locate data_hist anywhere and print exact full paths
def walk(d, prefix=""):
    for k in d.GetListOfKeys():
        name = k.GetName()
        obj = k.ReadObj()
        cls = k.GetClassName()
        if cls == "TDirectoryFile":
            walk(obj, prefix + name + "/")
        else:
            if name == "data_hist":
                print("\nFOUND data_hist at:", prefix + name)

walk(f, "")
PY

