// Port of model_functions.R and the calculation part of app.R:
// photosynthesis (FvCB) + stomatal conductance (Leuning) + leaf energy balance, solved per canopy height
// by the same damped fixed-point iteration as the R code.
(function (root) {
  'use strict';

  const Pa = 101325;
  const R = 8.31446261815324;
  const Dw20 = 24.2, v20 = 15.1, H47 = 0.47;

  function calculatePARCanopy(PARtop, z, h) {
    const d = h - z;
    const k = 0.49;
    const claiMax = 11.824 * H47 - 0.0105;
    const clai = claiMax * (d / h);
    return PARtop * Math.exp(-k * clai);
  }

  const temperatureCorrection = (T, D) => D * Math.pow((273.12 + T) / 293.2, 1.75);

  function calculateGb(d, T, u) {
    const Dw = temperatureCorrection(T, Dw20);
    const v = temperatureCorrection(T, v20);
    const TK = T + 273.15;
    const gbMmW = (2 * (0.664 * Math.pow(Dw, 2 / 3) * Math.pow(u, 0.5))) / (Math.pow(d, 0.5) * Math.pow(v, 0.17));
    return ((Pa / (R * TK)) * gbMmW) / 1000;
  }

  const latentHeat = (Tk) => 1.91846e6 * Math.pow(Tk / (Tk - 33.91), 2);
  const satVap = (Tc) => 613.65 * Math.exp((17.502 * Tc) / (240.97 + Tc));
  const Ta = (T, c, dHa) => Math.exp(c - dHa / (8.314e-3 * (273.15 + T)));
  const Tad = (T, c, dHa, dHd, dS) =>
    Math.exp(c - dHa / (8.314e-3 * (273.15 + T))) /
    (1.0 + Math.exp((dS * (T + 273.15) - dHd) / (8.314e-3 * (T + 273.15))));
  const NRH = (PAR, Abs, Jmax, Curv) => {
    const Q = Abs * PAR;
    return (Q + Jmax - Math.sqrt((Q + Jmax) * (Q + Jmax) - 4 * Curv * Q * Jmax)) / (2 * Curv);
  };

  // returns [A, G, Rd]
  function FvCB(PAR, Ci, T, Pa_, Vcmax25, Jmax25, gm25, Abs, Curv, Rd25) {
    const Pi = Ci * Pa_ * 1e-6;
    const Kc = Ta(T, 35.9774, 93.72);
    const Ko = Ta(T, 12.3772, 33.6);
    const O = 21.0;
    const Km = Kc * (1.0 + O / Ko);
    const GS = Ta(T, 11.187, 24.46);
    const Vcmax = Vcmax25 * Ta(T, 26.355, 65.33);
    const Jmax = Jmax25 * Ta(T, 17.71, 43.9);
    const gm = gm25 * Tad(T, 20.01, 49.6, 437.4, 1.4);
    const Rd = Rd25 * Ta(T, 18.715, 46.39);
    const J = NRH(PAR, 0.5 * Abs, Jmax, Curv);

    const a = -1.0 / gm;
    let b = (Vcmax - Rd) / gm + Pi + Km;
    let c = Rd * (Pi + Km) - Vcmax * (Pi - GS);
    let d = b * b - 4.0 * a * c;
    const Ac = (-b + Math.sqrt(Math.max(0.0, d))) / (2.0 * a);

    b = (J / 4.0 - Rd) / gm + Pi + 2.0 * GS;
    c = Rd * (Pi + 2.0 * GS) - (J / 4.0) * (Pi - GS);
    d = b * b - 4.0 * a * c;
    const Aj = (-b + Math.sqrt(Math.max(0.0, d))) / (2.0 * a);

    const G = (Rd * Km + Vcmax * GS) / (Vcmax / Rd);
    return [Math.min(Ac, Aj), G, Rd];
  }

  const leuning = (A, Ds, g0, g1, Cs, G, Ds0) => g0 + (g1 * A) / ((Cs - G) * (1.0 + Ds / Ds0));

  function energyBalance(PAR, Tair, E, gbLeaf, RH, Abssw, kSun) {
    const ea = satVap(Tair) * RH;
    const SH = (0.622 * ea) / (Pa - ea);
    const Cp = 1005.0 + 1820.0 * SH;
    const Tw = Tair;
    const Rabs = PAR * Abssw * kSun;
    const gbm = (gbLeaf * 8.314 * (Tair + 273.15)) / Pa;
    const netRad = Rabs + 2 * 0.95 * 5.67e-8 * (Math.pow(Tw + 273.15, 4) - Math.pow(Tair + 273.15, 4));
    const tran = latentHeat(Tair + 273.15) * E * 0.01801528;
    const dT = (netRad - tran) / (0.92 * Cp * gbm + 8 * 0.95 * 5.67e-8 * Math.pow(Tair + 273.15, 3));
    return Tair + dT;
  }

  function leafTranspiration(gs, gb, RH, Tair, Tl) {
    const ea = satVap(Tair) * RH;
    const es = satVap(Tl);
    const gt = 1.0 / (1.0 / gb + 1.0 / gs);
    return (gt * (es - ea)) / 101325;
  }

  function ciIntercellular(Ca, A, gs, gb) {
    const gtc = 1.0 / (1.6 / gs + 1.37 / gb);
    return Ca - A / gtc;
  }

  function dsSurface(Ca, Tl, Tair, A, gb, gs, RH) {
    const ea = satVap(Tair) * RH;
    const vpd = satVap(Tl) - ea;
    const Csurface = Ca - (1.37 * A) / gb;
    const gt = 1.0 / (1.0 / gb + 1.0 / gs);
    const Ds = vpd * (1.0 - gt / gb) * 1e-3;
    return [Ds, Csurface];
  }

  // Returns {Ci, Tl, gs, converged}. Mirrors the R iteration, including which values are returned at the break.
  function photosynthesisIteration(Ca, Tair, PPFD, gb, RH, g0, g1, Ds0, Vcmax25, Jmax25, gm25, Abs, Curv, Rd25, Abssw, kSun) {
    let Tl = Tair;
    let Ci = 0.7 * Ca;
    let gs = 0.5;
    const thC = 0.001, thT = 0.001, thG = 0.001;
    let iter = 0;
    const maxIter = 2000;
    let converged = true;
    for (;;) {
      iter++;
      const [A, G] = FvCB(PPFD, Ci, Tl, Pa, Vcmax25, Jmax25, gm25, Abs, Curv, Rd25);
      const [DsNew, CsNew] = dsSurface(Ca, Tl, Tair, A, gb, gs, RH);
      const gsNew = leuning(A, DsNew, g0, g1, CsNew, G, Ds0);
      let CiNew = ciIntercellular(Ca, A, gsNew, gb);
      CiNew = (CiNew + Ci) / 2;
      let TlNew;
      if (Math.abs(Ci - CiNew) < thC) {
        TlNew = energyBalance(PPFD, Tair, leafTranspiration(gsNew, gb, RH, Tair, Tl), gb, RH, Abssw, kSun);
        TlNew = (TlNew + Tl) / 2;
        if (Math.abs(Tl - TlNew) < thT && Math.abs(gs - gsNew) < thG) break;
      } else {
        TlNew = Tl;
      }
      if (iter >= maxIter) { converged = false; break; }
      Ci = CiNew; Tl = TlNew; gs = gsNew;
    }
    return { Ci, Tl, gs, converged };
  }

  // data: {X, Aux2_mean, CO2B_mean, H2OB_mean, FW_DIFF2_mean} arrays; inp: all slider values.
  // infinite=true reproduces the "Infinite gb" calculation.
  function computeProfile(data, inp, infinite) {
    const n = data.X.length;
    const adjH = 1 + inp.adjust_h2ob / 100, adjC = 1 + inp.adjust_co2b / 100,
      adjT = 1 + inp.adjust_temp / 100, adjW = 1 + inp.adjust_wind / 100;
    const out = { X: [], PAR: [], RH: [], gb: [], Ci: [], Tl: [], Tair: [], gs: [], A: [], converged: true };
    for (let i = 0; i < n; i++) {
      const H2OB = data.H2OB_mean[i] * adjH;
      const CO2B = data.CO2B_mean[i] * adjC;
      const Tair = data.FW_DIFF2_mean[i] * adjT;
      const u = data.Aux2_mean[i] * adjW;
      const PAR = calculatePARCanopy(inp.PAR_top, data.X[i], inp.H0_80);
      const RH = (H2OB * Pa / 1000) / satVap(Tair);
      const gb = infinite ? Infinity : inp.empirical_factor * calculateGb(inp.leaf_width, Tair, u);
      const r = photosynthesisIteration(CO2B, Tair, PAR, gb, RH, inp.g0, inp.g1, inp.Ds0,
        inp.Vcmax25, inp.Jmax25, inp.gm25, inp.Abs, inp.Curv, inp.Rd25, inp.Abssw, inp.kSun);
      const A = FvCB(PAR, r.Ci, r.Tl, Pa, inp.Vcmax25, inp.Jmax25, inp.gm25, inp.Abs, inp.Curv, inp.Rd25)[0];
      out.X.push(data.X[i]); out.PAR.push(PAR); out.RH.push(RH); out.gb.push(gb);
      out.Ci.push(r.Ci); out.Tl.push(r.Tl); out.Tair.push(Tair); out.gs.push(r.gs); out.A.push(A);
      if (!r.converged) out.converged = false;
    }
    return out;
  }

  // Flags a physically implausible solution: the iteration can settle on a 'runaway' state with a
  // very hot leaf and collapsed gs/A (a leaf >15 °C above air, or A falling to under half of the
  // row below it). Returns true if any height looks like that.
  function hasBreakdown(out) {
    for (let i = 0; i < out.Tl.length; i++) {
      if (out.Tl[i] - out.Tair[i] > 15) return true;
      if (i > 0 && out.A[i - 1] > 1 && out.A[i] < 0.5 * out.A[i - 1]) return true;
    }
    return false;
  }

  const api = { hasBreakdown, computeProfile, calculatePARCanopy, calculateGb };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.ShinyModel = api;
})(typeof window !== 'undefined' ? window : globalThis);
