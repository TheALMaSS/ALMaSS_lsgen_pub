"""Broad element groups shared by the validation analyses (same groups as Fig. 2 of the paper)."""
G = [("Arable field", [20]),
     ("Permanent grass", [26, 27, 33, 35, 514, 515, 512, 513, 218, 521]),
     ("Woodland and trees", [40, 41, 50, 55, 56, 57, 60, 503, 504, 505, 506, 507, 508, 509, 510, 511, 516, 517, 214, 97, 213, 217, 400]),
     ("Hedges and banks", [130, 140, 141]),
     ("Semi-natural", [94, 95, 110, 205, 206, 208, 209, 210, 98, 70, 100, 101, 201, 69, 520]),
     ("Field boundary and verge", [160, 13, 31, 58]),
     ("Built-up and roads", [5, 8, 9, 11, 12, 14, 15, 16, 17, 115, 118, 121, 122, 123, 202, 203, 204, 211, 212, 224, 300, 301, 304, 75]),
     ("Freshwater", [90, 96, 207, 219, 220, 221, 222, 223])]
NAMES = [g for g, _ in G] + ["Other"]
LUT = {t: i for i, (_, ts) in enumerate(G) for t in ts}
SEA = 80
def group(tole):
    return LUT.get(tole, len(G))
