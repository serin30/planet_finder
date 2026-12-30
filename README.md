# How small a planet can my code find?
파이썬 transit search on the star K2-3, plus a fake-planet (injection and recovery) experiment.

    pip install numpy
    python finder.py    # search and experiment, writes results.json (a few minutes)
    python build.py     # builds index.html (open it in a browser)

Data: `k2_3.csv` (detrended K2 light curve) from the test data of hippke/tls, MIT license (DATA_LICENSE).
Original observations: NASA K2. Star size and mass: Crossfield et al. 2015.
Published periods and radius ratios: Kruse et al. 2019.
Built with AI help.
