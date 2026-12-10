"""Original PG-NEW-v1 geometry functions. No input coordinates are bundled."""
import numpy as np

def quantize(x, cfg):
    return (np.rint(np.clip(x, 0, 1) * cfg["input_grid"]).astype(np.int64)
            * (cfg["grid"] // cfg["input_grid"])).tolist()

def make_case(family, n, seed, h, replicate, cfg, raw):
    fi = cfg["families"].index(family)
    rng = np.random.default_rng(np.random.SeedSequence([seed, n, fi, cfg["rng_namespace"]]))
    if family == "grid":
        m = int(np.ceil(np.sqrt(n)))
        axis = np.linspace(.15, .85, m)
        mesh = np.stack(np.meshgrid(axis, axis), axis=-1).reshape(-1, 2)
        origin = mesh[rng.permutation(len(mesh))[:n]]
        origin = np.clip(origin + rng.normal(0, cfg["grid_jitter_sd"], (n, 2)), .02, .98)
    elif family == "uniform":
        origin = rng.uniform(.05, .95, (n, 2))
    elif family == "cluster":
        centers = rng.uniform(.2, .8, (4, 2))
        labels = rng.integers(4, size=n)
        origin = np.clip(centers[labels] + rng.normal(0, cfg["cluster_sd"], (n, 2)), .02, .98)
    elif family == "packomania":
        origin = np.clip(raw[n][0] + rng.normal(0, cfg["packomania_jitter_sd"], (n, 2)), .02, .98)
    else:
        raise ValueError(family)
    targets = [np.clip(origin + rng.uniform(-cfg["move_halfwidth"], cfg["move_halfwidth"], (n, 2)), 0, 1)
               for _ in range(3)]
    return dict(id=f"pgnew-{family}-{n}-{seed}", family=family, n=n, seed=seed,
                stratum=h, replicate=replicate, origin=quantize(origin, cfg),
                targets=[quantize(t, cfg) for t in targets])

def validate(case, cfg):
    n, G = case["n"], cfg["grid"]
    quantum = G // cfg["input_grid"]
    assert len(case["targets"]) == 3
    for knot in [case["origin"], *case["targets"]]:
        assert len(knot) == n and all(len(p) == 2 for p in knot)
        assert all(type(v) is int and 0 <= v <= G and v % quantum == 0 for p in knot for v in p)
        if len(set(map(tuple, knot))) != n:
            raise ValueError("coincident_quantized_centers")
    if any(t == case["origin"] for t in case["targets"]):
        raise ValueError("zero_path")
