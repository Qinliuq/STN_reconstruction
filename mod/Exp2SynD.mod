COMMENT
Exp2Syn with per-connection short-term depression (configuration F3, GPe->STN).

Kinetics as NEURON's Exp2Syn (tau1 rise, tau2 decay, peak-normalised so that a rested connection's event of weight w
gives peak conductance w). Depression: one-pool Tsodyks-Markram resource model, depression only, state kept PER
NetCon (each GP train -> STN cell connection depresses independently):
  before an event at t, recovery since the previous event: R <- 1 - (1 - R) exp(-(t - tlast)/tau_rec)
  event amplitude = w * R; then R <- R (1 - U)
R starts at R0 (set to the steady state of the connection's mean rate, so the run starts depressed, not rested).
U = 0 gives no depression (plain Exp2Syn with per-event weight w).
Parameters (results/gpe_openloop_F3/parameters.md): Atherton et al. 2013 (J Neurosci 33:7130) recovery tau 17.3 s;
U fitted to their steady-state depression at 1 and 33 Hz.
ENDCOMMENT

NEURON {
    POINT_PROCESS Exp2SynD
    RANGE tau1, tau2, e, i, g, U, tau_rec, R0
    NONSPECIFIC_CURRENT i
}

UNITS {
    (nA) = (nanoamp)
    (mV) = (millivolt)
    (uS) = (microsiemens)
}

PARAMETER {
    tau1 = 0.4 (ms) <1e-9,1e9>
    tau2 = 7.7 (ms) <1e-9,1e9>
    e = -84 (mV)
    U = 0.037 (1) <0,1>
    tau_rec = 17300 (ms) <1e-9,1e12>
    R0 = 1 (1) <0,1>
}

ASSIGNED {
    v (mV)
    i (nA)
    g (uS)
    factor
}

STATE {
    A (uS)
    B (uS)
}

INITIAL {
    LOCAL tp
    if (tau1/tau2 > 0.9999) {
        tau1 = 0.9999*tau2
    }
    if (tau1/tau2 < 1e-9) {
        tau1 = tau2*1e-9
    }
    A = 0
    B = 0
    tp = (tau1*tau2)/(tau2 - tau1) * log(tau2/tau1)
    factor = -exp(-tp/tau1) + exp(-tp/tau2)
    factor = 1/factor
}

BREAKPOINT {
    SOLVE state METHOD cnexp
    g = B - A
    i = g*(v - e)
}

DERIVATIVE state {
    A' = -A/tau1
    B' = -B/tau2
}

NET_RECEIVE(weight (uS), R, tlast (ms)) {
    INITIAL {
        R = R0
        tlast = t
    }
    R = 1 - (1 - R)*exp(-(t - tlast)/tau_rec)
    A = A + weight*R*factor
    B = B + weight*R*factor
    R = R*(1 - U)
    tlast = t
}
