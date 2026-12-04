"""Hit rates of ``reverse`` / ``mimic`` for released models.

Generated from the reverse hit-rate study of the open-v5 model; do not edit by hand (the Python and R tables must stay identical).

For a held-out knockdown whose measured response in another cell type is used as the signature, ``main[i]`` is the fraction of
cases in which the true knockdown ranked within the top ``HIT_K[i]`` of all input genes (cross-validation over the training
knockdowns; the model had not seen the true knockdown). ``upper`` is the same with the signature measured in the same system (an
upper bound). ``status`` is ``experimental`` when the table overestimated the rate on separate held-out knockdowns; ``low`` marks
systems where a signature from another cell type is barely better than chance (below 3 x chance within the top 100)."""

HIT_K = (1, 5, 10, 20, 50, 100, 200, 500, 1000)
TABLES = {
    "ffd29937a76aa98adfff8f52c03067cfeec60a174b8c98a4730203f6db929fcf": {
        "k562_gwps": {"status": "calibrated", "low": False, "main": (0.0029, 0.0102, 0.0165, 0.0257, 0.0435, 0.0626, 0.0869, 0.1286, 0.1755), "upper": (0.0142, 0.0449, 0.0681, 0.0965, 0.1368, 0.1652, 0.1928, 0.229, 0.272)},
        "hct116": {"status": "experimental", "low": False, "main": (0.0015, 0.0056, 0.0089, 0.0138, 0.0233, 0.0338, 0.0482, 0.0772, 0.1125), "upper": (0.0071, 0.0221, 0.0308, 0.0415, 0.0568, 0.0716, 0.0881, 0.112, 0.1474)},
        "hek293t": {"status": "experimental", "low": False, "main": (0.0008, 0.0026, 0.0047, 0.0076, 0.0153, 0.0249, 0.0405, 0.074, 0.116), "upper": (0.0021, 0.0066, 0.01, 0.0169, 0.0281, 0.0417, 0.0558, 0.088, 0.1217)},
        "cd4_rest": {"status": "calibrated", "low": True, "main": (0.0003, 0.0012, 0.0019, 0.0034, 0.0062, 0.0108, 0.0186, 0.038, 0.0676), "upper": (0.0344, 0.0787, 0.1051, 0.139, 0.1995, 0.2598, 0.3317, 0.4477, 0.5322)},
        "cd4_stim8hr": {"status": "experimental", "low": True, "main": (0.0005, 0.0011, 0.002, 0.0031, 0.0065, 0.0112, 0.0184, 0.0374, 0.0679), "upper": (0.074, 0.1569, 0.2017, 0.2578, 0.3471, 0.4332, 0.525, 0.6482, 0.735)},
        "cd4_stim48hr": {"status": "calibrated", "low": True, "main": (0.0001, 0.0005, 0.001, 0.0022, 0.0051, 0.0096, 0.0175, 0.0408, 0.0722), "upper": (0.0719, 0.1645, 0.2216, 0.2848, 0.3855, 0.4701, 0.5722, 0.6897, 0.7663)},
        "kolf2_strong": {"status": "calibrated", "low": False, "main": (0.0004, 0.0023, 0.0049, 0.0076, 0.0157, 0.0304, 0.0511, 0.0874, 0.1287), "upper": (0.0024, 0.0073, 0.017, 0.0242, 0.0436, 0.0695, 0.1082, 0.1591, 0.2302)},
        "rpe1_essential": {"status": "calibrated", "low": False, "main": (0.0062, 0.0249, 0.0406, 0.0644, 0.1134, 0.1551, 0.202, 0.2773, 0.3488), "upper": (0.0404, 0.1316, 0.1903, 0.257, 0.3335, 0.3911, 0.4339, 0.4829, 0.5226)},
        "jurkat_essential": {"status": "calibrated", "low": False, "main": (0.0058, 0.0213, 0.0329, 0.0523, 0.084, 0.115, 0.1485, 0.2012, 0.2553), "upper": (0.0265, 0.0915, 0.1364, 0.1956, 0.2722, 0.3274, 0.3774, 0.4384, 0.5)},
        "hepg2_essential": {"status": "calibrated", "low": False, "main": (0.0063, 0.0253, 0.0405, 0.0617, 0.1029, 0.1454, 0.2007, 0.2867, 0.3573), "upper": (0.0343, 0.1311, 0.1802, 0.2448, 0.3174, 0.3726, 0.4196, 0.4795, 0.5225)},
    },
}
