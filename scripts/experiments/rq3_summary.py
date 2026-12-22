import sys, os
import pandas as pd

FL = [("FW1", "fw_63min_52bdbc"), ("FW2", "fw_20min_a2a9d9"), ("FW3", "p_f4b8f781"),
      ("MC1", "mc_4min_e021c8"), ("MC2", "mc_3min_abf090"), ("MC3", "f_49c36b77")]
M = ["point", "lin", "bogdanov", "chord", "arc"]


def main(d="data/rq3"):
    frames = []
    for name, f in FL:
        a = os.path.join(d, f"{f}_rq3.csv"); b = os.path.join(d, f"{f}_rq3_arc.csv")
        if not (os.path.exists(b) and os.path.getsize(b) > 0):
            print(f"{name}: arc csv missing, skipped"); continue
        x = pd.read_csv(a); y = pd.read_csv(b)
        assert len(x) == len(y) and (x.kind.values == y.kind.values).all(), name
        x["arc"] = (y.n_fail > 0).astype(int)
        x["flight"] = name
        frames.append(x)
    df = pd.concat(frames)
    pd.set_option("display.width", 200)
    for typ in ["bar", "axb", "int"]:
        s = df[df.type == typ]
        print(f"\n=== {typ}: detection rate (%) by param, all flights pooled (n per cell = {len(s) // s.param.nunique()})")
        print((s.groupby("param")[M].mean() * 100).round(1).to_string())
        print(f"--- {typ}: per flight, min over params of detection rate (%)")
        print((s.groupby(["flight", "param"])[M].mean().groupby("flight").min() * 100).round(1).to_string())
    print("\n=== misses (false accepts) per method, all scenarios:")
    print((len(df) - df[M].sum()).to_string())
    print(f"total zones: {len(df)}")


if __name__ == "__main__":
    main(*sys.argv[1:])
