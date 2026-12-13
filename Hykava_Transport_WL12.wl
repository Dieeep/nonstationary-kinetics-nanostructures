(* ::Package:: *)
(* Numerical model for the master's thesis of V. A. Hykava.
   Wolfram Language 12.x compatible source.
   Units: z in nm, energy in eV, time in fs, electrostatic potential in V. *)

ClearAll["Global`*"];

(* ---------- Physical constants ---------- *)
hbarEVFS = 0.6582119569;               (* hbar, eV fs *)
k0EVNM2  = 0.0380998212;               (* hbar^2/(2 m0), eV nm^2 *)
eps0SI   = 8.8541878128*10^-12;        (* F/m *)
qElectron = 1.602176634*10^-19;         (* C *)

(* ---------- Data model ---------- *)
ClearAll[CreateLayer];
CreateLayer[name_String, widthNM_?NumericQ, potentialEV_?NumericQ,
   massRel_?NumericQ, epsRel_?NumericQ] :=
 Association[
   "Name" -> name,
   "WidthNM" -> N[widthNM],
   "PotentialEV" -> N[potentialEV],
   "MassRel" -> N[massRel],
   "EpsRel" -> N[epsRel]
 ];

ClearAll[DefaultLayers];
DefaultLayers[] := {
  CreateLayer["Left contact", 15., 0.00, 0.067, 12.9],
  CreateLayer["Barrier 1",     2., 0.25, 0.091, 12.0],
  CreateLayer["Quantum well",  5., 0.00, 0.067, 12.9],
  CreateLayer["Barrier 2",     2., 0.25, 0.091, 12.0],
  CreateLayer["Right contact",26., 0.00, 0.067, 12.9]
};

ClearAll[BuildProfiles];
BuildProfiles[layers_List, hNM_?NumericQ] := Module[
  {widths, edges, totalL, z, idx, v, m, eps},
  widths = Lookup[layers, "WidthNM"];
  edges = Prepend[Accumulate[widths], 0.];
  totalL = Last[edges];
  z = N[Range[0., totalL, hNM]];
  If[Abs[Last[z] - totalL] > 10^-10, z = Append[z, totalL]];
  idx[x_] := 1 + Count[edges[[2 ;; -2]], b_ /; x >= b];
  v = Map[Lookup[layers[[idx[#]]], "PotentialEV"] &, z];
  m = Map[Lookup[layers[[idx[#]]], "MassRel"] &, z];
  eps = Map[Lookup[layers[[idx[#]]], "EpsRel"] &, z];
  Association[
    "Layers" -> layers,
    "Z" -> z,
    "HNM" -> (z[[2]] - z[[1]]),
    "LengthNM" -> totalL,
    "EdgesNM" -> edges,
    "PotentialEV" -> v,
    "MassRel" -> m,
    "EpsRel" -> eps
  ]
];

(* ---------- Initial state and absorbing boundary ---------- *)
ClearAll[GaussianPacket];
GaussianPacket[z_List, x0NM_?NumericQ, sigmaNM_?NumericQ,
   energyEV_?NumericQ, leftMassRel_?NumericQ] := Module[
  {h, k, psi, norm},
  h = z[[2]] - z[[1]];
  k = Sqrt[energyEV leftMassRel/k0EVNM2];
  psi = Exp[-(z - x0NM)^2/(4 sigmaNM^2)] Exp[I k z];
  psi[[1]] = 0.; psi[[-1]] = 0.;
  norm = Sqrt[Total[Abs[psi]^2] h];
  N[psi/norm]
];

ClearAll[CAPProfile];
CAPProfile[z_List, widthNM_?NumericQ, eta0EV_?NumericQ, power_Integer:3] := Module[
  {L, eta},
  L = Last[z];
  eta = Table[0., {Length[z]}];
  Do[
    If[z[[j]] < widthNM,
      eta[[j]] = eta0EV ((widthNM - z[[j]])/widthNM)^power
    ];
    If[z[[j]] > L - widthNM,
      eta[[j]] = eta0EV ((z[[j]] - (L - widthNM))/widthNM)^power
    ];
    , {j, Length[z]}];
  eta
];

(* ---------- Hamiltonian with coordinate-dependent effective mass ---------- *)
ClearAll[BuildHamiltonian];
BuildHamiltonian[profiles_Association, hartreeEV_List, capEV_List] := Module[
  {z, h, m, v, nInt, aL, aR, diag, lower, upper},
  z = profiles["Z"];
  h = profiles["HNM"];
  m = profiles["MassRel"];
  v = profiles["PotentialEV"] + hartreeEV;
  nInt = Length[z] - 2;

  (* Interface coefficient corresponds to (1/m) at half-nodes. *)
  aL = (k0EVNM2/h^2) 2./(m[[2 ;; -2]] + m[[1 ;; -3]]);
  aR = (k0EVNM2/h^2) 2./(m[[2 ;; -2]] + m[[3 ;; -1]]);

  diag = aL + aR + v[[2 ;; -2]] - I capEV[[2 ;; -2]];
  lower = -Rest[aL];
  upper = -Most[aR];

  SparseArray[
    {
      Band[{1, 1}] -> diag,
      Band[{2, 1}] -> lower,
      Band[{1, 2}] -> upper
    },
    {nInt, nInt}
  ]
];

(* ---------- Poisson equation ---------- *)
ClearAll[PoissonPotential];
PoissonPotential[profiles_Association, rhoCM3_List,
   phiLeft_:0., phiRight_:0.] := Module[
  {z, hM, eps, epsHalf, left, right, diag, lower, upper, a, b, phiInt},
  z = profiles["Z"];
  hM = profiles["HNM"] 10^-9;
  eps = profiles["EpsRel"];

  (* Harmonic averaging preserves flux across material interfaces. *)
  epsHalf = 2. Most[eps] Rest[eps]/(Most[eps] + Rest[eps]);
  left = Most[epsHalf];
  right = Rest[epsHalf];
  diag = left + right;
  lower = -Rest[left];
  upper = -Most[right];

  a = SparseArray[
    {
      Band[{1, 1}] -> diag,
      Band[{2, 1}] -> lower,
      Band[{1, 2}] -> upper
    },
    {Length[z] - 2, Length[z] - 2}
  ];

  (* -d/dz(eps_r d phi/dz) = rho/eps0. *)
  b = (rhoCM3[[2 ;; -2]]/eps0SI) hM^2;
  b[[1]] += left[[1]] phiLeft;
  b[[-1]] += right[[-1]] phiRight;
  phiInt = LinearSolve[a, b];
  Join[{N[phiLeft]}, N[phiInt], {N[phiRight]}]
];

(* ---------- Crank-Nicolson step ---------- *)
ClearAll[CNStep];
CNStep[psiFull_List, hamiltonian_SparseArray, dtFS_?NumericQ] := Module[
  {n, id, a, b, rhs, psiIntNew, out},
  n = Length[psiFull] - 2;
  id = IdentityMatrix[n, SparseArray];
  a = id + I dtFS/(2 hbarEVFS) hamiltonian;
  b = id - I dtFS/(2 hbarEVFS) hamiltonian;
  rhs = b . psiFull[[2 ;; -2]];
  psiIntNew = LinearSolve[a, rhs];
  out = ConstantArray[0. + 0. I, Length[psiFull]];
  out[[2 ;; -2]] = psiIntNew;
  out
];

ClearAll[DiscreteNorm];
DiscreteNorm[psi_List, hNM_?NumericQ] := N[Total[Abs[psi]^2] hNM];

(* ---------- Self-consistent Schrodinger-Poisson step ---------- *)
ClearAll[SelfConsistentStep];
SelfConsistentStep[
   profiles_Association, psiN_List, phiStart_List, dtFS_?NumericQ,
   sheetDensityM2_?NumericQ, donorProfileM3_List, capEV_List,
   maxIterations_Integer:12, tolerance_?NumericQ:10^-6,
   mixing_?NumericQ:0.7] := Module[
  {z, h, psiGuess, psiNew, phi, phiNew, phiMixed, densityNM1,
   electronDensityM3, rho, hartreeEV, ham, errPsi, errPhi,
   iterations = 0},

  z = profiles["Z"];
  h = profiles["HNM"];
  psiGuess = psiN;
  phi = phiStart;

  Do[
    iterations = k;
    densityNM1 = 0.5 (Abs[psiN]^2 + Abs[psiGuess]^2);
    electronDensityM3 = sheetDensityM2 densityNM1 10^9;
    rho = qElectron (donorProfileM3 - electronDensityM3);

    phiNew = PoissonPotential[profiles, rho, 0., 0.];
    phiMixed = mixing phiNew + (1. - mixing) phi;

    (* For an electron, electrostatic potential energy in eV is -phi[V]. *)
    hartreeEV = -phiMixed;
    ham = BuildHamiltonian[profiles, hartreeEV, capEV];
    psiNew = CNStep[psiN, ham, dtFS];

    errPsi = Sqrt[Total[Abs[psiNew - psiGuess]^2] h]/
      Max[10^-15, Sqrt[Total[Abs[psiNew]^2] h]];
    errPhi = Max[Abs[phiMixed - phi]];

    psiGuess = psiNew;
    phi = phiMixed;
    If[errPsi < tolerance && errPhi < tolerance, Break[]];
    , {k, 1, maxIterations}];

  Association[
    "Psi" -> psiGuess,
    "PhiV" -> phi,
    "Iterations" -> iterations,
    "PsiError" -> N[errPsi],
    "PhiErrorV" -> N[errPhi]
  ]
];

(* ---------- Full simulation ---------- *)
ClearAll[RunSimulation];
RunSimulation[
   profiles_Association, dtFS_?NumericQ, steps_Integer,
   packetX0NM_?NumericQ, packetSigmaNM_?NumericQ,
   packetEnergyEV_?NumericQ, sheetDensityM2_?NumericQ,
   capWidthNM_?NumericQ:5., capEta0EV_?NumericQ:0.08,
   saveEvery_Integer:40] := Module[
  {z, h, m, psi, phi, cap, Lm, donor, snapshots = <||>, norms,
   iterations, result, n},

  z = profiles["Z"];
  h = profiles["HNM"];
  m = profiles["MassRel"];
  psi = GaussianPacket[z, packetX0NM, packetSigmaNM, packetEnergyEV, First[m]];
  phi = ConstantArray[0., Length[z]];
  cap = CAPProfile[z, capWidthNM, capEta0EV, 3];

  Lm = profiles["LengthNM"] 10^-9;
  donor = ConstantArray[sheetDensityM2/Lm, Length[z]];

  norms = ConstantArray[0., steps + 1];
  iterations = ConstantArray[0, steps];
  norms[[1]] = DiscreteNorm[psi, h];
  AssociateTo[snapshots, 0 -> Association["Psi" -> psi, "PhiV" -> phi]];

  Do[
    result = SelfConsistentStep[
      profiles, psi, phi, dtFS, sheetDensityM2, donor, cap,
      12, 10^-6, 0.7
    ];
    psi = result["Psi"];
    phi = result["PhiV"];
    iterations[[n]] = result["Iterations"];
    norms[[n + 1]] = DiscreteNorm[psi, h];

    If[Mod[n, saveEvery] == 0 || n == steps,
      AssociateTo[snapshots, n -> Association["Psi" -> psi, "PhiV" -> phi]]
    ];
    , {n, 1, steps}];

  Association[
    "Profiles" -> profiles,
    "DtFS" -> dtFS,
    "Steps" -> steps,
    "Snapshots" -> snapshots,
    "Norms" -> norms,
    "SelfConsistencyIterations" -> iterations,
    "CAP" -> cap,
    "Parameters" -> Association[
      "PacketX0NM" -> packetX0NM,
      "PacketSigmaNM" -> packetSigmaNM,
      "PacketEnergyEV" -> packetEnergyEV,
      "SheetDensityM2" -> sheetDensityM2
    ]
  ]
];

ClearAll[RunDefaultExample];
RunDefaultExample[] := Module[{profiles},
  profiles = BuildProfiles[DefaultLayers[], 0.2];
  RunSimulation[profiles, 0.05, 800, 7.5, 1.8, 0.16, 2.*10^14, 5., 0.08, 200]
];

(* ---------- Visualisation ---------- *)
ClearAll[SnapshotPlot];
SnapshotPlot[result_Association, step_Integer] := Module[
  {profiles, z, v, snaps, s, psi, density, maxD, scaledV, time},
  profiles = result["Profiles"];
  z = profiles["Z"];
  v = profiles["PotentialEV"];
  snaps = result["Snapshots"];
  s = Lookup[snaps, step, Missing["NotSaved"]];
  If[MissingQ[s], Return[$Failed]];
  psi = s["Psi"];
  density = Abs[psi]^2;
  maxD = Max[density];
  scaledV = If[Max[v] > 0., v/Max[v] 0.9 maxD, v];
  time = step result["DtFS"];
  ListLinePlot[
    {
      Transpose[{z, density}],
      Transpose[{z, scaledV}]
    },
    PlotRange -> All,
    PlotLegends -> {"|Psi|^2", "potential (scaled)"},
    AxesLabel -> {"z, nm", "density"},
    PlotLabel -> Row[{"t = ", NumberForm[time, {6, 2}], " fs"}],
    ImageSize -> Large
  ]
];

ClearAll[SimulationViewer];
SimulationViewer[result_Association] := Module[{keys},
  keys = Sort[Keys[result["Snapshots"]]];
  Manipulate[
    SnapshotPlot[result, keys[[k]]],
    {{k, 1, "Saved time layer"}, 1, Length[keys], 1},
    SaveDefinitions -> True
  ]
];

(* ---------- Verification tests ---------- *)
ClearAll[RunFixedHamiltonian];
RunFixedHamiltonian[profiles_Association, psi0_List, dtFS_?NumericQ,
   steps_Integer, capEV_List] := Module[
  {h, ham, n, id, a, b, solver, psi, norms, k},
  h = profiles["HNM"];
  ham = BuildHamiltonian[profiles, ConstantArray[0., Length[psi0]], capEV];
  n = Length[psi0] - 2;
  id = IdentityMatrix[n, SparseArray];
  a = id + I dtFS/(2 hbarEVFS) ham;
  b = id - I dtFS/(2 hbarEVFS) ham;
  solver = LinearSolve[a];
  psi = psi0;
  norms = ConstantArray[0., steps + 1];
  norms[[1]] = DiscreteNorm[psi, h];
  Do[
    psi[[2 ;; -2]] = solver[b . psi[[2 ;; -2]]];
    psi[[1]] = 0.; psi[[-1]] = 0.;
    norms[[k + 1]] = DiscreteNorm[psi, h];
    , {k, 1, steps}];
  Association["Psi" -> psi, "Norms" -> norms]
];

ClearAll[ClosedDomainNormTest];
ClosedDomainNormTest[] := Module[
  {layers, profiles, z, psi0, result, drift},
  layers = {CreateLayer["Uniform", 40., 0., 0.067, 12.9]};
  profiles = BuildProfiles[layers, 0.1];
  z = profiles["Z"];
  psi0 = GaussianPacket[z, 10., 2., 0.08, 0.067];
  result = RunFixedHamiltonian[
    profiles, psi0, 0.02, 1000, ConstantArray[0., Length[z]]
  ];
  drift = Max[Abs[result["Norms"] - First[result["Norms"]]]];
  Association["MaxNormDrift" -> N[drift], "Norms" -> result["Norms"]]
];

ClearAll[BoxEigenError];
BoxEigenError[hNM_?NumericQ, dtFS_:0.002, tMaxFS_:1.] := Module[
  {L = 40., mRel = 0.067, layers, profiles, z, psi0, norm0, steps,
   result, energy, exact, error},
  layers = {CreateLayer["Uniform", L, 0., mRel, 12.9]};
  profiles = BuildProfiles[layers, hNM];
  z = profiles["Z"];
  psi0 = Sqrt[2./L] Sin[Pi z/L];
  psi0[[1]] = 0.; psi0[[-1]] = 0.;
  norm0 = Sqrt[Total[Abs[psi0]^2] profiles["HNM"]];
  psi0 = psi0/norm0;
  steps = Round[tMaxFS/dtFS];
  result = RunFixedHamiltonian[
    profiles, N[psi0], dtFS, steps, ConstantArray[0., Length[z]]
  ];
  energy = (k0EVNM2/mRel) (Pi/L)^2;
  exact = psi0 Exp[-I energy (steps dtFS)/hbarEVFS];
  error = Sqrt[Total[Abs[result["Psi"] - exact]^2] profiles["HNM"]];
  N[error]
];

ClearAll[SchrodingerConvergenceTest];
SchrodingerConvergenceTest[] := Module[{hs, errors, orders},
  hs = {0.4, 0.2, 0.1, 0.05};
  errors = BoxEigenError /@ hs;
  orders = Prepend[
    Table[Log[errors[[i - 1]]/errors[[i]]]/Log[hs[[i - 1]]/hs[[i]]],
      {i, 2, Length[hs]}],
    Missing["NotApplicable"]
  ];
  Transpose[{hs, errors, orders}]
];

ClearAll[PoissonManufacturedError];
PoissonManufacturedError[hNM_?NumericQ] := Module[
  {L = 40., epsR = 12.9, phi0 = 0.1, layers, profiles, z, lM,
   exact, rho, calc, error},
  layers = {CreateLayer["Uniform", L, 0., 0.067, epsR]};
  profiles = BuildProfiles[layers, hNM];
  z = profiles["Z"];
  lM = L 10^-9;
  exact = phi0 Sin[Pi z/L];
  rho = eps0SI epsR (Pi/lM)^2 exact;
  calc = PoissonPotential[profiles, rho, 0., 0.];
  error = Sqrt[Total[(calc - exact)^2] profiles["HNM"]/L];
  N[error]
];

ClearAll[PoissonConvergenceTest];
PoissonConvergenceTest[] := Module[{hs, errors, orders},
  hs = {0.8, 0.4, 0.2, 0.1};
  errors = PoissonManufacturedError /@ hs;
  orders = Prepend[
    Table[Log[errors[[i - 1]]/errors[[i]]]/Log[hs[[i - 1]]/hs[[i]]],
      {i, 2, Length[hs]}],
    Missing["NotApplicable"]
  ];
  Transpose[{hs, errors, orders}]
];

(* Typical workflow in Mathematica 12:

   Get["Hykava_Transport_WL12.wl"];
   closedTest = ClosedDomainNormTest[];
   schConv = SchrodingerConvergenceTest[];
   poisConv = PoissonConvergenceTest[];
   result = RunDefaultExample[];
   SimulationViewer[result]

*)
