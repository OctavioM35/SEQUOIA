# config.py


# ============================================================
# 1. Paths
# ============================================================

from astropy.units import TR


results = (
    "/home/octaio-m/PycharmProjects/PythonProject/TFG/DANSur_22-master/simulations/pruebafinal"
)

# ============================================================
# 2. Event selection
# ============================================================

sxs_simulation =  [ # Masas simétricas, baja diferencia de spin
    "SXS:BBH:0198", "SXS:BBH:0310", "SXS:BBH:0311", "SXS:BBH:0574",
    "SXS:BBH:0584", "SXS:BBH:0593", "SXS:BBH:0610", "SXS:BBH:0613",
    "SXS:BBH:1142", "SXS:BBH:1143", "SXS:BBH:1222", "SXS:BBH:1354",
    "SXS:BBH:1413", "SXS:BBH:1415", "SXS:BBH:1416", "SXS:BBH:1504",
    "SXS:BBH:1511", "SXS:BBH:1513", "SXS:BBH:2109", "SXS:BBH:2112",
    "SXS:BBH:2114", "SXS:BBH:2127", "SXS:BBH:2130", "SXS:BBH:2331",
    "SXS:BBH:2425", "SXS:BBH:2506", "SXS:BBH:2510", "SXS:BBH:3702",
    "SXS:BBH:3706", "SXS:BBH:3707", "SXS:BBH:3708", "SXS:BBH:3924",
    "SXS:BBH:3984",

    "SXS:BBH:0305", "SXS:BBH:0307", "SXS:BBH:0312", "SXS:BBH:0313",
    "SXS:BBH:0314", "SXS:BBH:0315", "SXS:BBH:0318", "SXS:BBH:0354",
    "SXS:BBH:0371", "SXS:BBH:0375", "SXS:BBH:0399", "SXS:BBH:0407",
    "SXS:BBH:0410", "SXS:BBH:0440", "SXS:BBH:0448", "SXS:BBH:0451",
    "SXS:BBH:0464", "SXS:BBH:0530", "SXS:BBH:0554", "SXS:BBH:0591",
    "SXS:BBH:0599", "SXS:BBH:0611", "SXS:BBH:0612", "SXS:BBH:1223",
    "SXS:BBH:1351", "SXS:BBH:1353", "SXS:BBH:1376", "SXS:BBH:1377",
    "SXS:BBH:1412", "SXS:BBH:1414", "SXS:BBH:1491", "SXS:BBH:1505",
    "SXS:BBH:1508", "SXS:BBH:1510", "SXS:BBH:2111", "SXS:BBH:2115",
    "SXS:BBH:2116", "SXS:BBH:2118", "SXS:BBH:2119", "SXS:BBH:2120",
    "SXS:BBH:2121", "SXS:BBH:2123", "SXS:BBH:2124", "SXS:BBH:2128",
    "SXS:BBH:2129", "SXS:BBH:2332", "SXS:BBH:2335", "SXS:BBH:2336",
    "SXS:BBH:2337", "SXS:BBH:2339", "SXS:BBH:2342", "SXS:BBH:2348",
    "SXS:BBH:3911", "SXS:BBH:3925", "SXS:BBH:3928", "SXS:BBH:3980",
    "SXS:BBH:4430",

    # Masas asimétricas, baja diferencia de spin
    "SXS:BBH:0201", "SXS:BBH:0412", "SXS:BBH:1148", "SXS:BBH:1150",
    "SXS:BBH:1152", "SXS:BBH:1166", "SXS:BBH:1167", "SXS:BBH:1174",
    "SXS:BBH:1178", "SXS:BBH:1179", "SXS:BBH:1221", "SXS:BBH:1494",
    "SXS:BBH:2125", "SXS:BBH:2136", "SXS:BBH:2139", "SXS:BBH:2140",
    "SXS:BBH:2142", "SXS:BBH:2155", "SXS:BBH:2157", "SXS:BBH:2158",
    "SXS:BBH:2163", "SXS:BBH:2265", "SXS:BBH:2367", "SXS:BBH:2483",
    "SXS:BBH:2497", "SXS:BBH:2498", "SXS:BBH:2501", "SXS:BBH:2502",
    "SXS:BBH:2507", "SXS:BBH:2511", "SXS:BBH:3865", "SXS:BBH:3914",

    # Masas asimétricas, alta diferencia de spin
    "SXS:BBH:0317", "SXS:BBH:0387", "SXS:BBH:0461", "SXS:BBH:0513",
    "SXS:BBH:0631", "SXS:BBH:1147", "SXS:BBH:1387", "SXS:BBH:1483",
    "SXS:BBH:1484", "SXS:BBH:1485", "SXS:BBH:1486", "SXS:BBH:1489",
    "SXS:BBH:1512", "SXS:BBH:2110", "SXS:BBH:2134", "SXS:BBH:2135",
    "SXS:BBH:2137", "SXS:BBH:2138", "SXS:BBH:2141", "SXS:BBH:2143",
    "SXS:BBH:2144", "SXS:BBH:2147", "SXS:BBH:2148", "SXS:BBH:2149",
    "SXS:BBH:2150", "SXS:BBH:2153", "SXS:BBH:2154", "SXS:BBH:2156",
    "SXS:BBH:2159", "SXS:BBH:2160", "SXS:BBH:2161", "SXS:BBH:2162",
    "SXS:BBH:2353", "SXS:BBH:2358", "SXS:BBH:2360", "SXS:BBH:2361",
    "SXS:BBH:2362", "SXS:BBH:2366", "SXS:BBH:2427", "SXS:BBH:3903",
    "SXS:BBH:3904", "SXS:BBH:3905", "SXS:BBH:3906", "SXS:BBH:3909",
    "SXS:BBH:3981", "SXS:BBH:4431",
]

# ============================================================
# 3. Inference configuration-
# ============================================================

resume = False  # True -> resume previous run, False -> start new run           

# Supported models:            Link to respective papers and/or githubs):
#     - DANSur                https://arxiv.org/abs/2412.06946 ; https://github.com/osvaldogramaxo/DANSur_22/
#     - NRHybSur3dq8          https://github.com/sxs-collaboration/gwsurrogate/blob/master/tutorial/website/NRHybSur2dq15.ipynb
#     - NRSur7dq4             https://arxiv.org/abs/1905.09300

surrogate_model_to_use = [ 'DANSurHM', 'NRSur7dq4' , 'NRHybSur3dq8']  # Options: 'DANSurHM', 'NRSur7dq4' , 'NRHybSur3dq8'

#False -> reruns already finished events
#True -> skips processed events
skip = True

npoints = 500

stopping = 1

sampling_seed = 0

# ============================================================
# 4. dicc initialization
# ============================================================
dicc = {
    "geocent_time": 'to be determined',

    # --------------------------------------------------------
    # Duration and sampling frequency configuration
    # --------------------------------------------------------

    "duration": 'to be determined',

    "sampling-frequency": 2048,

    # --------------------------------------------------------
    # Waveform parameter configuration
    # --------------------------------------------------------

    "waveform": {

        "reference-frequency": 'to be determined',
        "minimum-frequency": 'to be determined',

    },


    # --------------------------------------------------------
    # Event times configuration
    # --------------------------------------------------------
    "surrogate_model": 'to be determined',
    "geocent_time": 'to be determined',
    "trigger_time":  'to be determined',
    "roll_off": 0,

    # --------------------------------------------------------
    # Marginalization configuration
    # --------------------------------------------------------

    "marginalization": {

        "distance": False,
        "phase": True,
        "time": True,
        "jitter-time": False,
    },
        # =====================================================
        # Inference configuration
        # =====================================================

        "inference": {

            "resume": resume,
            "npoints": npoints,
            "stopping": stopping,
            "skip": skip,
            "sampling-seed": sampling_seed,

        },

        "signal": {
        "timeseries_H1": 'to be determined',
        "h_plus_uniform": 'to be determined',
        "h_cross_uniform": 'to be determined',
        "t_uniform": 'to be determined',
         },
        "signal_sxs": None,
        "generated_waveform": None,
        "inyection" : None,
        "phase": None
    }

# #- Symmetric masses, low spin difference ((4<q<2, |chi1 - chi2| < 0.2))
# SXS:BBH:0198
# SXS:BBH:0310
# SXS:BBH:0311
# SXS:BBH:0574
# SXS:BBH:0584
# SXS:BBH:0593
# SXS:BBH:0610
# SXS:BBH:0613
# SXS:BBH:1142
# SXS:BBH:1143
# SXS:BBH:1222
# SXS:BBH:1354
# SXS:BBH:1413
# SXS:BBH:1415
# SXS:BBH:1416
# SXS:BBH:1504
# SXS:BBH:1511
# SXS:BBH:1513
# SXS:BBH:2109
# SXS:BBH:2112
# SXS:BBH:2114
# SXS:BBH:2127
# SXS:BBH:2130
# SXS:BBH:2331
# SXS:BBH:2425
# SXS:BBH:2506
# SXS:BBH:2510
# SXS:BBH:3702
# SXS:BBH:3706
# SXS:BBH:3707
# SXS:BBH:3708
# SXS:BBH:3924
# SXS:BBH:3984






# #-Symmetric masses, high spin difference
# SXS:BBH:0305
# SXS:BBH:0307
# SXS:BBH:0312
# SXS:BBH:0313
# SXS:BBH:0314
# SXS:BBH:0315
# SXS:BBH:0318
# SXS:BBH:0354
# SXS:BBH:0371
# SXS:BBH:0375
# SXS:BBH:0399
# SXS:BBH:0407
# SXS:BBH:0410
# SXS:BBH:0440
# SXS:BBH:0448
# SXS:BBH:0451
# SXS:BBH:0464
# SXS:BBH:0530
# SXS:BBH:0554
# SXS:BBH:0591
# SXS:BBH:0599
# SXS:BBH:0611
# SXS:BBH:0612
# SXS:BBH:1223
# SXS:BBH:1351
# SXS:BBH:1353
# SXS:BBH:1376
# SXS:BBH:1377
# SXS:BBH:1412
# SXS:BBH:1414
# SXS:BBH:1491
# SXS:BBH:1505
# SXS:BBH:1508
# SXS:BBH:1510
# SXS:BBH:2111
# SXS:BBH:2115
# SXS:BBH:2116
# SXS:BBH:2118
# SXS:BBH:2119
# SXS:BBH:2120
# SXS:BBH:2121
# SXS:BBH:2123
# SXS:BBH:2124
# SXS:BBH:2128
# SXS:BBH:2129
# SXS:BBH:2332
# SXS:BBH:2335
# SXS:BBH:2336
# SXS:BBH:2337
# SXS:BBH:2339
# SXS:BBH:2342
# SXS:BBH:2348
# SXS:BBH:3911
# SXS:BBH:3925
# SXS:BBH:3928
# SXS:BBH:3980
# SXS:BBH:4430




# #-ASymmetric masses, low spin difference (2<q<4, |chi1 - chi2| < 0.2)
# SXS:BBH:0201
# SXS:BBH:0412
# SXS:BBH:1148
# SXS:BBH:1150
# SXS:BBH:1152
# SXS:BBH:1166
# SXS:BBH:1167
# SXS:BBH:1174
# SXS:BBH:1178
# SXS:BBH:1179
# SXS:BBH:1221
# SXS:BBH:1494
# SXS:BBH:2125
# SXS:BBH:2136
# SXS:BBH:2139
# SXS:BBH:2140
# SXS:BBH:2142
# SXS:BBH:2155
# SXS:BBH:2157
# SXS:BBH:2158
# SXS:BBH:2163
# SXS:BBH:2265
# SXS:BBH:2367
# SXS:BBH:2483
# SXS:BBH:2497
# SXS:BBH:2498
# SXS:BBH:2501
# SXS:BBH:2502
# SXS:BBH:2507
# SXS:BBH:2511
# SXS:BBH:3865
# SXS:BBH:3914




# #-ASymmetric masses, high spin difference (2<q<4, |chi1 - chi2| > 0.2)
# SXS:BBH:0317
# SXS:BBH:0387
# SXS:BBH:0461
# SXS:BBH:0513
# SXS:BBH:0631
# SXS:BBH:1147
# SXS:BBH:1387
# SXS:BBH:1483
# SXS:BBH:1484
# SXS:BBH:1485
# SXS:BBH:1486
# SXS:BBH:1489
# SXS:BBH:1512
# SXS:BBH:2110
# SXS:BBH:2134
# SXS:BBH:2135
# SXS:BBH:2137
# SXS:BBH:2138
# SXS:BBH:2141
# SXS:BBH:2143
# SXS:BBH:2144
# SXS:BBH:2147
# SXS:BBH:2148
# SXS:BBH:2149
# SXS:BBH:2150
# SXS:BBH:2153
# SXS:BBH:2154
# SXS:BBH:2156
# SXS:BBH:2159
# SXS:BBH:2160
# SXS:BBH:2161
# SXS:BBH:2162
# SXS:BBH:2353
# SXS:BBH:2358
# SXS:BBH:2360
# SXS:BBH:2361
# SXS:BBH:2362
# SXS:BBH:2366
# SXS:BBH:2427
# SXS:BBH:3903
# SXS:BBH:3904
# SXS:BBH:3905
# SXS:BBH:3906
# SXS:BBH:3909
# SXS:BBH:3981
# SXS:BBH:4431