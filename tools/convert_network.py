"""Makes the files in src/improve/data from the airfoil optimisation project.

    python tools/convert_network.py PATH_TO/airfoil-geometry-optimization

network.bin holds little-endian 32-bit floats: 14 input means, 14 input scales, then for
each of the five networks and each of its four layers the biases and the weights, one
row per input. training.csv has a line per training airfoil: its name, its 14 shape
numbers, and those of its best design.
"""
import array
import csv
import json
import sys
from pathlib import Path

source = Path(sys.argv[1])
target = Path(__file__).parent.parent / "src" / "improve" / "data"
models = source / "MATLAB" / "Surrogate" / "models"
model = json.loads((models / "model_B.json").read_text())
domain = json.loads((models / "model_B_domain.json").read_text())

numbers = array.array("f", model["mean"] + model["scale"])
for network in model["networks"]:
    for weights, biases in zip(network["weights"], network["biases"]):
        numbers.extend(biases)
        for row in weights:
            numbers.extend(row)
if sys.byteorder == "big":
    numbers.byteswap()
(target / "network.bin").write_bytes(numbers.tobytes())

with open(source / "results" / "population" / "cst_coefficients.csv", newline="") as file:
    designs = {row["tag"]: row for row in csv.DictReader(file)}
keys = [f"{side}{i}" for side in ("Au", "Al") for i in range(7)]
lines = []
for name, seed in zip(domain["training_airfoils"], domain["training_seeds"]):
    best = designs[f"{name}_robusttrip_s1"]
    values = [f"{v:.8f}" for v in seed + [float(best[k]) for k in keys]]
    lines.append(",".join([name.replace("_", " "), *values]))
(target / "training.csv").write_text("\n".join(lines) + "\n", newline="\n")
print("distance limit", domain["max_distance"], "error limit", domain["max_median_error"])
