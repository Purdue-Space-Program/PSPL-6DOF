peqNormal = load('peqNormal.mat');
peq1900 = load('peq1900.mat');
peq25s = load('peq25s.mat');
FcLengths = load('FcLengths.mat');
grapherPSP(1006, "PEQ", FcLengths, peqNormal, "Distance from Aft [in]", "PEQ [lbf]", "plotX2", FcLengths, "plotY2", peq1900, "plotX3", FcLengths, "plotY3", peq25s, "legend", ["Thrust: 1500 lbf; Burn Time: 19.7 s", "Thrust: 1900 lbf; Burn Time: 19.7 s", "Thrust: 1500 lbf; Burn Time: 25 s"])
