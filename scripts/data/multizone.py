import copy
import json
import sys

SHIFT = 2000 * 65536


def main(src, prefix):
    pol = json.load(open(src))
    for m in (1, 4, 16):
        doc = copy.deepcopy(pol)
        doc["policy"] = f"M{m}"
        zones = pol["zones"][:m]
        for c in range(1, m // 4):
            for z in pol["zones"]:
                z = copy.deepcopy(z)
                z["kind"] = f"{z['kind']}_c{c}"
                z["verts"] = [[x + c * SHIFT, y] for x, y in z["verts"]]
                zones.append(z)
        doc["zones"] = zones
        json.dump(doc, open(f"{prefix}_M{m}.json", "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
