# Guide to the geometry and measurement results

Start with [the experiment and its assumptions](README.md). The links below lead to individual derivations, counterexamples and checks. Each result uses the particular measurement rule and equations stated in its own note.

## How to read the evidence

Start with the [five results](README.md#five-results-worth-checking). The longer entries below form a research notebook. The arithmetic and sensor questions can be read separately from the chiral gravity calculations.

The default for general claims in this index is a **written argument under the stated hypotheses**. The [single-prime classification](arithmetic/Guide.md), [exact transition-table cost](arithmetic/tables/General.md) and [two-member theorem](arithmetic/tables/Family.md) are checked in Lean. The [calendar test](arithmetic/tables/calendar/README.md) has a separate Lean bound for two ordinary residue counters. The CPU timings are measurements. The geometric and physical arguments are separate. A result file records what the associated program reproduced. A program can use exact arithmetic on a sample without checking a universal statement.

| Evidence | Example | What it covers |
|---|---|---|
| Formal proof | [Lean source](arithmetic/PrimeABC.lean) | Reachability, classification, uniqueness, order and counts at a single odd prime power. |
| Finite geometry | [Simultaneous moves](arithmetic/frames.md) and [recovering full triangles](arithmetic/triangles.md) | Written proofs, explicit words and tests that include every one of the 115,248 motions at 49 up to sign. |
| Exhaustive finite enumeration | [Return checks](arithmetic/returns.py) | The explicitly enumerated residue systems. See the separate general proof for other odd prime powers. |
| Exact identities | [Bianchi I calculation](metric/check_onshell.py) | Laurent polynomial coefficients for the displayed diagonal equations. Choosing and transcribing the equations requires separate scrutiny. |
| Exact inequalities | [Response comparison](response/check_response.py) | Rational brackets certify one score reversal. Other decimal outputs come from floating-point arithmetic. |
| Sampled checks | [Causal example](metric/check_causal.py) | 512 seeded rational jets. Global claims about causal paths require the proof. |
| Numerical calculations | [Probe responses](response/results.txt) | Numerical spectra, weights and small-prime examples. |
| Written local theorem | [Combining weak waves](metric/waverigidity.md) | The [script](metric/check_waverigidity.py) tests component identities, spanning and polarization. It cannot verify analytic existence or the argument at every order. |

**Priority for independent checking.** Compare the [five-page example](paper/Bianchi-I.pdf) with the real metric and canonical conventions of [Krasnov and Mitsou, Eqs. (5.66) and (6.1)](https://arxiv.org/pdf/2012.05706#page=29). Compare the homogeneous solution with [earlier work](https://arxiv.org/pdf/1510.05820#page=21). The [six-component Lorentz theory](https://arxiv.org/pdf/2106.05803#page=16) has a different determinant density and counts modes on generic fields.

**Archived preprint.** Alexander Eastwood, [*A sharp third-order reality test for anisotropic Bianchi I perturbations in chiral determinant gravity*](paper/Bianchi-I-rank-26.pdf), Zenodo, version 1, 24 December 2026. [DOI 10.5281/zenodo.25620692](https://doi.org/10.5281/zenodo.25620692) · [BibTeX](paper/Bianchi-I-rank-26.bib) · [Worked example](paper/Bianchi-I-rank-26.md#a-worked-example) · [Verification supplement](rank/covariant519/README.md). The formal, analytic and smooth extensions below are separate working notes.

**[One polarized wave](rank/selection/polarized/README.md).** In the normalized holomorphic class on a periodic de Sitter background, let $W$ be the lowest weight of a changed term, counting $`\mathrm{tr}\,U^2`$ once and $\det U$ twice. Some real-cone continuation exists through amplitude order $2W-2$. Every continuation fails at $2W-1$, even allowing higher coefficients to vary in all three spatial directions. See the [construction](rank/selection/polarized/calculation.md), [separation argument](rank/selection/polarized/sampling.md) and [direct seventh-order check](rank/selection/polarized/direct.md).

**[Selecting the Einstein action](rank/selection/README.md).** In a normalized holomorphic pure-connection class, [one two-direction pattern](rank/selection/onepattern.md) extends with a real Lorentzian cone through amplitude order $N$ exactly when the density agrees with Einstein through degree $N+1$. The [conformal proof](rank/selection/cone.md) gives a quadratic test for the narrower polynomial family. [Counterexamples](rank/selection/limits.md) bound the conclusion. [Three symbolic checks](rank/selection/check.py) accompany the written argument.

**[Aligned standing wave at isotropy](rank/standing/README.md).** A periodic de Sitter wave has a [quadratic extension](rank/standing/quadratic.md). At cubic amplitude the [spatial identity](rank/standing/cubic.md) and [full matrix test](rank/standing/cubic_witness.md) obstruct the same specified first variation. The [Einstein control](rank/standing/einstein.md) passes through cubic amplitude. [Run all five checks](rank/standing/check.py) with SymPy 1.14. This working note leaves other first variations open.

**[Quantitative standing-wave bound](rank/standing/bound/README.md).** The phase minimum of two normalized cubic combinations is bounded above and below by positive constants times $p^{10}/(1+p^2)$. A [Lean proof](rank/standing/bound/WaveBound.lean) checks the scalar theorem. The [independent polynomial calculation](rank/standing/bound/offshell.py) retains the spatial errors and tests the need for those constraints. [Prior work and search limits](rank/standing/bound/prior-work.md).

**Linearized rank theorem.** [The proof by frequency direction](rank/README.md) covers every positive anisotropic diagonal event of the specified system. The [three-eigenspace certificate](rank/sharp.md) proves rank 26 by order two off eigendirections. At order two the rank on eigenvectors is [25 or 24](rank/axialcondition.md#exact-rank-at-the-second-derivative), according as the transverse entries differ or agree. Eigenvectors need exactly three derivatives. A [spatial reconstruction estimate](rank/spatial.md) extends the statement to fields. A [double zero](rank/contact.md) rules out a simple-root shortcut. Isotropic nonzero modes stop at 22 and homogeneous modes at 19. The [39 separate checks](rank/check.py) need [additional dependencies](rank/requirements.txt). These ranks concern fixed multipliers and do not count nonlinear degrees of freedom.

**Families versus individual modes.** The [formal and analytic result](rank/formal.md) uses a monotone scalar as time, periodic harmonic coordinates and a symmetric electric frame. The [algebra checks](rank/covariant.py) test local identities. Convergence and the induction are written arguments. [Exact field orders](rank/fields.md) and [residual bounds](rank/residual.md) depend on the domain. A [smooth local theorem](rank/smooth.md) extends the argument to individual exact solutions on a fixed three-torus that are small perturbations in a sufficiently strong norm. The [explicit upper bound](rank/four.md) is intended only as a proof of finiteness. A [four-block calculation](rank/blockloss.md) gives sharp loss five on one axis for a family of backgrounds. The [eigenvector estimate](rank/axialcondition.md) determines when the sharp loss is two, three or five, including the transition rates. The [bounded transverse estimate](rank/oblique.md) proves the full crossover at one reciprocal background for all bounded transverse offsets. The [fixed cone estimate](rank/cone.md) controls offsets up to a positive fraction of the axial frequency, with no numerical aperture claimed. The [global estimate](rank/directions.md) covers every real direction at these entries. The optimal loss on mean-zero fields [depends on the period lattice](rank/lattices.md). The [typical orientation](rank/typical.md) has a logarithmic threshold. The [sharp constants](rank/extremes.md) lead to a [frequency window criterion](rank/windows.md) and [two exceptional ray profiles](rank/rayjets.md). The [marked-torus classification](rank/normal.md) gives ten real constants after fixing the clock and frame. Check the short-interval hypothesis, uniformity of the estimates and freedom of slicing independently.

**Joint controls.** The [routing group](metric/jointticks.md) preserves the binary incidence code of the retained types. One physical device permits inequivalent optimal actions even with a global control. The [finite calculation](metric/check_jointticks.py) checks both fixed devices. The [lift theorem](metric/lifts.md) gives an exact test on the combined record and spinor action for the specified root rotations and sign construction. [Dual-code enumeration](metric/check_lifts.py) and [column-space enumeration](metric/check_liftcounts.py) agree. [Minimum size](metric/minimal.md) and its [extension](metric/unrestricted.md) compare optimal selections on one device. The [operator-norm test](metric/robust.md) uses the designated sectors and canonical signs. For a specified address exchange, [one test of 164 forward requests](metric/finite.md) has exact minimum $2\sin(3\pi/49)$ over target words, phases and exact sector implementations. A [shared implementation](metric/jointarc.md) can have strictly greater worst-case error than separate choices for each test. A [prepared workspace](metric/blank.md) of dimension $d$ tested on an input subspace of dimension $r$ allows vanishing infimum error exactly when $5d\ge32r$ and exact finite-word matching exactly when $45d\ge512r$ for those ten tests. [Reusable programs and two detector motions](metric/program.md) clarify which extra assumptions enter the problem. These are model-dependent results about possible routes.

**Measurement dynamics.** With the blank fixed as one readout, [equally fast detectors](metric/fast.md) can give identical answers and different returned states under independent or shared controls. With a free basis a [minimum squared speed](metric/action.md) selects the conditional operation even for noisy calibration. This requires an imposed cost and a chosen binary question.

**Reading the detector.** A [finite independent reference](metric/downstream.md) cannot make overlapping energy components perfectly distinguishable under conservation. For a specific orthogonal encoding the best error with 16 reference energies is about 0.61%. A detector redesigned for an energy-incoherent reader has a [sharp accuracy and motion bound](metric/caprule.md) at five multiplicity caps. At 57, identical probabilities can hide opposite conditional phases. With an unrestricted final readout, [internal energy exchange](metric/disturb.md) can lower the repeatable cost, and a [resonant counterexample](metric/resonance.md) shows why the conditional input assumption matters.

**Full detector size.** Under the simple-spectrum assumptions below, [one address needs 64 dimensions](metric/fullpointer.md) including empty levels. For two addresses the [six exact tradeoffs](metric/tradeoff.md) favor different preparations when counting occupied and total levels. A second model requires [energy-preserving controls](metric/energyblocks.md). With $L$ occupied energies and $m$ transitive labels the full dimension is at least $mL$, attainable. Two directions require a maximum multiplicity of 50, 57 or 64 depending on the preparation. For one example the cheaper space still allows perfect readout with unchanged data at a 9.65% motion penalty.

**Counting occupied energies.** For $m=8^k$ equally likely answers under continuous conservation and a simple detector spectrum, [the exact minimum for eight](metric/levels.md) is 14, with bounds $m+8$ to $2(m-1)$ at larger powers. [Two approximate checks](metric/robustodd.md) give a penalty even with small conservation errors. Requiring [covariance of the whole motion](metric/orbit448.md) raises the count to 28 for one direction and 448 for two. This allows a readout mixing energies. A separate [propagation estimate](metric/localread.md) shows that bounded local strengths and fixed time force the cost to grow linearly in the number of cells. Interaction range alone permits a bounded infimum.

**Changing the measuring apparatus.** The [many-answer rule](metric/multiread.md) compares the costs for independent and jointly controlled arithmetic labels. An [average error budget](metric/bayes.md) favors the more frequent answer. With a [mixed blank](metric/mixed.md), each answer needs room for the entire initial support to attain the free binary minimum. [Conservation](metric/conservation.md) adds a condition at each occupied energy. With separate conservation the [best assignment of energy levels](metric/partition.md) can give exactly two different conditional operations. Allow [energy exchange](metric/exchange.md) and even a detector with one state per energy can be perfectly repeatable while two equally good implementations leave distinguishable data. If the final readout can mix energies, [conservation throughout the motion](metric/arcparity.md) gives a parity obstruction for equally likely outcomes.

**Shared cost and transport.** The [classification of reversible updates](metric/routing.md) distinguishes preserving the full independent control group from preserving simultaneous controls. The [finite test](metric/check_routing.py) verifies the small examples and the one-slot group calculation. The argument for arbitrary slot count is in the note.

## Can increasing prime precision give spacetime?

[Overview and the example at seven](arithmetic/precision.md). The following arguments use three different spaces. The finite checks illustrate each proof.

| Setting | Results |
|---|---|
| One compatible orbit | [Exact factors and a uniform order obstruction](arithmetic/limit.md), [approximate real coordinates](arithmetic/stability.md). |
| Motions | [Null test and order classification](arithmetic/arrow.md), [four-conjugate cancellation](arithmetic/motions.md). |
| Additive displacements | [What one reversible word forces](arithmetic/orders.md), [the cost of changing a separate label](arithmetic/labels.md). |
| Short integer representatives | [Sign and real cone](arithmetic/window.md), [first loop](arithmetic/threshold.md), [single histories](arithmetic/sampling.md), [common calibration](arithmetic/bridge.md), [elapsed time from interval counts](arithmetic/intervals.md). |
| Two columns | [Fourth coordinate and opposite pulses](arithmetic/area.md), [exact information cost of a separate trial](arithmetic/framecost.md). |

## Can a physical principle select the gravitational law?

* **Two copies of one device.** [An entangled input](metric/parallelclock.md) selects the rotation rule without a private quantum memory, given the notebook benchmark. The extra error from a turn can start at fifth order when testing several copies together. Without a record the [independent two-slot optimum](metric/coin.md) has a sharp threshold, and a shared coin can improve it.
* **Should we read the record first?** [Three rotations](metric/priors.md) give an example in which joint processing beats every read-first correction, even for mixed records. The guessing threshold depends on the prior and the record ensemble. For [eight cube settings](metric/regime.md) almost reaching the guessing error can take fewer spins than reaching it exactly. [Three randomized messages](metric/trine.md) have a unique optimal triangle for small boosts in the separate unknown-setting test.
* **A notebook can hide a turn.** The [sharp short-trip orders](metric/notebooktime.md) are three for a qubit alone, five with a private notebook and three with a private quantum reference. A continuous damping rule meets the bounds for the first two. The cubic obstruction returns with the notebook if the qubit evolution must be reversible.
* **Recovery with a missing record.** A [general recovery identity](metric/identityweight.md) gives the exact product rule for independent channels. For [one hidden rotation across many spins](metric/collective.md), the limiting problem reduces to phases on a ball. The signed ABC controller with overlapping requests can need [64, 108, 235 or 256 labels](metric/resolution.md) in the specified regime. [One randomized bit](metric/twomessages.md) in the unknown momentum test gives a sharp improvement of cubic order.
* **A packet calculator.** [Two shapes in a plane](metric/packetplane.md) determine all twelve-ray conversion probabilities. The algebraic degree can reach eight. A packet with both orientations supplied can reveal a label that five identical inputs cannot reveal without error.

* **How close to optimal?** In the quantum reference test, [first-order accuracy relative to the best channel](metric/clockerror.md) selects the rotation generated by the anti-Hermitian part of the connection under exact composition. Its extra error is $`s^3|A\times J|/24+O(s^4)`$. Matching through cubic order tests the clock.
* **How many launches?** For the local gradient and Hessian condition [five fixed velocities are necessary and sufficient with the stated design](metric/fiveclock.md). The criterion uses four-row determinants and a classical pentad. [Six launches suffice at a common speed](metric/launchcube.md) on the cube or icosahedron. The five-letter word BBBBB works on the latter from every starting label.
* **One lost decision or many?** [The optimal shared rotation error](metric/sharednoise.md) can approach a nonzero limit while the error for independent choices vanishes. Partial classical and quantum records and the momentum test have explicit bounds. [An unknown launch distribution](metric/unknownboost.md) changes the order of the loss. Three randomized messages can suppress the first-order term under the specified communication model.
* **How many exact successors?** [Packet conversion](metric/packetrates.md) gives both input thresholds, exact small-packet probabilities and rates. Nine copies on the twelve-direction design yield one successor with certainty, two through four with probability $9/10$, and five with zero chance.

* **Does the best rule compose?** [Subdividing free fall](metric/routeclock.md) tests the channel itself. Two nonzero boosts obstruct successive optimal qubit-only channels. A record allows aligned boosts. With either a classical or quantum record a cubic rotation obstructs changes of direction. Six velocity choices at each event suffice under the curvature and optimality hypotheses.
* **What else travels?** [Following a massive particle's momentum](metric/movingprobe.md) preserves spin information while allowing measurable boosts. When the momentum is forgotten, sharp recovery bounds show that two shared slots can fare either better or worse than two independent ones.
* **Is an extra register free?** [Multiple species and copying](metric/flavorflux.md) give a calibrated intensity test of the clock. Transporting the blank register removes its force. The allowed local gauge rotations depend on whether copying is coherent.
* **How many copies buy one ABC update?** For [one exact output on twelve directions](metric/raypacket.md), six or seven identical inputs give success $3/5$, eight give $4/5$ and nine give certainty, even though the input label still cannot be identified without risk of error.

* **Which clock measures free fall?** [Four spinor directions and two velocities](metric/spinclock.md) fix the scale up to a constant under a specified deterministic transport rule. Six pairwise overlaps suffice to first order. [A separate conserved-current argument](metric/spinflux.md) classifies smooth pointwise readings of one Weyl field. Changing the detector transport, calibration or kinetic prescription can defeat the inference.
* **What if trials can be discarded?** [Sharp conditional errors](metric/boostcost.md) distinguish checking one unknown qubit from checking it together with its records. The two optimal success operations on a qubit are unique above the threshold for exact transport when testing all states and all quantum references respectively. A binary classical flag already enforces the second error.
* **Which triangle labels steer the probes?** [Three and five](metric/spinrays.md) give spanning designs allowing reflections. Move B has best worst-case fidelity $2/3$ on one unknown qubit. [Signed steering under linked controls](metric/raymemory.md) needs exactly $L^r 2^k$ memory states for a future yes-or-no query. The ATG sharing cost depends on which labels are required.

* **Start with separated pulses.** [Three disjoint incoming wave packets](metric/preparation.md) supply exact local initial data in each candidate. If arbitrarily weak continuations through the meeting stay close in the specified derivatives, the equations force addition of their leading curvature responses. No differentiable solution map in amplitude is needed.
* **Specify only the light cone.** [Six fixed profile families](metric/conformalphase.md) suffice when all their real mixtures pass that continuation test. An unknown volume phase can be eliminated using curvature at a second event. This selects the action within the analytic chiral class. The canonical Einstein metric is real on a connected patch with nonzero Weyl curvature somewhere. A conformally flat example shows the exception.
* **Keep the clock question separate.** [Seven families under a real analytic scale rule](metric/realscale.md) suffice using only first variations at a single event through two derivatives. A positive real rescaling still allows the metric of physical clocks to fail the Einstein condition.
* **Test what determines a detector score.** [Full complex basis independence](metric/wavescore.md) with nonzero quadratic response already fixes scaled entanglement fidelity in the one-use model. With averaged settings the weak-wave requirement can instead be combined with additional assumptions. The arithmetic words ACAAAC and CCAC provide a second frame and a separate calibration test. The score alone leaves the post-measurement state free.

* **Require weak waves to combine.** For normalized holomorphic chiral actions and algebraic holomorphic metric scales, the [local addition property](metric/waverigidity.md) selects the Einstein density and scale. It suffices to allow arbitrary real combinations of the first-order curvature data of eight exact wave families on three rays. This removes the prior frozen stability and detector comparison assumptions. It retains a specific field, stationarity, a real Lorentzian metric and a regularity condition at de Sitter.
* **Check both directions.** The [individual type N waves](metric/commonwave.md) solve every candidate, but [a pair with rotated polarization](metric/wavepair.md) cannot be varied together in the competing polynomial theories. The [Einstein construction](metric/tangents.md) extends any finite set of local analytic solution curves to a common family with those entire curves as axes. This is local with free boundary data.

* **Test actual solutions.** [Spatially homogeneous solutions](metric/onshell.md) of each candidate realize every nearby diagonal shape. Real disturbances can test stationarity on these backgrounds. A finite list of such histories can still hide another law.
* **Ask whether short waves remain bounded.** In the [frozen equations after removing the gauge freedom](metric/wavebound.md), losing one of the two amplitudes produces growth proportional to frequency at fixed time along a sequence of modes. The resulting stability requirement leaves one parameter free.
* **Combine two small disturbances.** Under a specific reality prescription, [one mixed spatial curvature reading](metric/metricreality.md) would fix that parameter to the Einstein value, independently of the detector comparison. We construct real local Einstein data giving this signal. Candidates with different parameters still admit special real homogeneous solutions.
* **Reverse the filter.** [Equal joint failure for a filter and its adjoint](metric/contrasttest.md) forces the brightness difference to vanish through fourth order under strict verification. A fifth-order difference is possible. The implication uses the verifier model and leaves the choice of action open.

* **Count possible wave amplitudes.** In a family of analytic chiral connection theories, [two amplitudes in three null directions on every nearby test background](metric/nullscore.md) plus one cubic brightness comparison uniquely select the square-root action near isotropy. The comparison measures a known polynomial discriminant within this model. Both assumptions are needed.
* **Protect a clock.** With a fixed reference and a programmed phase, [suppressing quadratic visibility loss](metric/phaseaction.md) against enough weak disturbances is equivalent to stationarity. Two different phase laws have the same local resource scaling and disagree on a Lorentzian field.
* **Use finite ABC controls.** The [four-letter shift CCAC](metric/encodingtest.md) in independent random arithmetic frames selects the entanglement fidelity score under the encoding comparison. Every unitary that implements the comparison entangles at least 441 of the 576 pairs of model rays.
* **Let the decoder remember.** A [single bit defeats the 168-step preparation schedule](metric/tourscore.md) on the second trial. For repeated individual scores, an exact law with the smallest support uses one random trit per trial and a new three-bit basis choice initially and after each public report.

* **Score the recovered state.** For [rotation-invariant preparations](metric/recordaction.md), optimal state recovery gives a loss whose integral has the same stationary equations as the definite Riemannian pure connection action. An alternative score based on purity separates the theories. A phase example obstructs the direct Lorentzian extension.
* **Move the detector.** If a [three-setting protection test](metric/recordsym.md) passes for one observer, it fails in every other rest frame for nonzero fields. With the source-free Yang–Mills law the test restricts the spacetime to a conformally flat family and leaves its local scale free.
* **Measure the source.** [Nine null flux readings](metric/recordhorizon.md) recover the gauge stress from timelike path comparisons. A local horizon balance would imply the Einstein equation. The click record by itself does not enforce that balance.
* **Change the tides.** [Finite-energy perturbations of a scalar gravitational field](metric/recordshadow.md) keep the calibrated records intact, even with all clock histories at a finite set of stations. At other prescribed positions on a slice all nine trace-free Ricci components can change.

* **Try changing the encoding.** Requiring [two equivalent shift errors](metric/scorechoice.md) to have the same joint pass rate selects entanglement fidelity within a specified family of tests. Two calibrations tell when the action survives without that requirement.
* **Return to the triangles.** [Exact complex three-level tests](metric/arithscore.md) select seven among odd primes if antiunitary moves are allowed. The real version selects five. Both give the same stationary equation and discard higher digits.
* **Recover the phase.** [Four spinors on two paths](metric/complexloops.md) can measure the missing complex curvature products given suitable filters and a phase convention. Even with these data the continued loss takes both signs at fixed trace.

## Can gauge interference determine geometry?

* [Twenty fixed planar measurements](metric/gaugesky.md) recover all leading planar losses at an event for a smooth SU(2) field in four dimensions. If they fit a positive area metric throughout a region, that metric is Einstein. If two fields fit and differ in their mixed products throughout the region, the metric has constant nonzero sectional curvature. One joint comparison then resolves the two local choices. The metric is Riemannian. Unitary transport alone does not enforce the area condition.

* [Calibrated quantum paths](metric/gaugechannel.md) give a sharp test for the area law via preservation of a full three-level state to leading order. Exact block coding can remove this restriction if only the total click count becomes classical. The [adjustable detector](metric/gaugeframe.md) also treats indefinite curvature and finds a fair-coin exception.
* [Nearly perfect readings](metric/gaugestability.md) can hide arbitrary trace-free Ricci curvature at one point, even with exact first derivatives and source-free Yang–Mills fields. A bound using two derivatives controls the defect.
* [Two clock rates](metric/gaugelight.md) recover the Lorentzian metric from exact cones and gauge data if we impose the Einstein equation with known coupling and nonzero gauge stress somewhere. Without that stress the worst case takes five rates for a known cosmological term and six otherwise.

## How many records preserve the evidence?

* [Count forests of a graph](metric/flagcost.md) to price exact statistical summaries of independent binary observations conditioned on common settings with affine probabilities. The result applies even to randomized summaries with private randomness. Recovering the actual outcome string is a stronger requirement.

## Can a light beam read out curvature?

* **Choose the next direction from the data.** [Feedback](metric/skyfeedback.md) lowers the ideal count from 16 to 10. Thirteen directions give uniform linear accuracy for bounded intensity errors on an amplitude band away from zero. The last direction in the ideal two-stage experiment needs [nine menu entries](metric/skymenu.md) on the specified second meridian and [even with the whole sky available](metric/freemenu.md), keeping the same first meridian. With a different initial layout, [twelve adaptive queries](metric/secant.md) attain the sharp square-root rate for intensity errors. Four follow-ups in the noise-controlled test can share [a pool of seven](metric/skyfeedback.md#in-degree-four-a-pool-of-seven-suffices-for-the-four-follow-ups).
* **Estimate from raw areas.** With $r$ bounded derivatives of screen curvature, [the sharp uniform rate](metric/rawarea.md) from absolute area error $`\eta`$ is $`\eta^{r/(r+4)}`$ on the stated band. [Thirteen directions are minimal even in smooth vacuum](metric/conestrip.md) for this rate when $`r\ge2`$, with the same observation length and potentially varying neighborhood thickness.
* **Share the controller.** [Overlapping sets of controls](metric/scanmemory.md) govern which fine directions have to be available as well as which spinor signs need correction. The limiting tensor cost can depend on whether all copies are reset together.
* **Test a whole triangle.** [Three static clocks](metric/beamtriangle.md) can miss independent tides despite matching all link times, directions, infinitesimal beam evolution and full parallel transport. The static vacuum can even be curved when all three corner tides vanish.

* **Detect it.** For infinitely thin, initially parallel beams with no focus, [five sky directions](metric/nullsky.md) guarantee detection of nonzero Weyl curvature at one event in an Einstein spacetime. Four may miss it. In a one-sided vacuum, even the full sky can hide a change of phase that reverses the sign of a curvature invariant.
* **Measure it at one event.** [Sixteen fixed launch directions](metric/skyrecord.md) are necessary and sufficient for recovery up to phase from the leading area-loss coefficients in Ricci-flat spacetime. A two-pass scanner connects this count to the triangle moves. Changing the lap requirement changes the optimum from 168 records to 12.
* **Track it on one ray.** [The full area histories](metric/polarwaves.md) from four calibrated launches determine its transverse curvature in a specified parallel frame. Any three fixed twist-free preparations can fail for unrestricted smooth vacuum profiles. The note gives exact plane waves that defeat a variety of measurements with no preferred transverse direction.
* **Deliver a shared record on time.** The [joint deadline and sender test](metric/timepairs.md) gives exact probabilities for a line of quantum stations. Deadlines and message limits sometimes multiply their costs. In other placements a single obstruction explains both.

## What can a clock network actually tell us?

* **A finite blind spot.** [The static vacuum construction](metric/invisible.md) preserves every station rate, link time and endpoint direction of any finite flat array. It allows independent small changes of all five tidal components at every station. [Three beam areas](metric/invisible.md#6-three-more-readings-that-can-expose-a-hidden-tide) test for a nonzero tide at their common origin under a no-focus condition.
* **How to spend a timing budget.** For fixed sufficiently large reading budgets, the [sharp worst-case error rates](metric/finiteclock.md) are $`\eta^{2/5}`$ for averages and $`\eta^{1/2}`$ when keeping both directions. These bounds require calibrated coordinates, quantitative smoothness and a choice of placements depending on the error bound $`\eta`$. No gravitational field law is imposed here.
* **A test of a proposed law.** In three spatial dimensions [dense stationary data](metric/vacuumtest.md) test the full vacuum equation even where the rotation vanishes. The note gives higher-dimensional limits on what the lowest-order coefficients can reveal.
* **What a quantum link supplies.** For fixed independent pure pairs with individual communication caps, the [rate and overlap exponent](metric/purepairs.md) depend on the entanglement spectra and the available messages. Mean budgets give a different answer from hard limits on every run.

## Can a changing geometry lift the curvature restriction?

**Yes, and some fields also move correctly.** An [exact non-Abelian wave](geometry/beam.md) solves both the detector and source-free Yang–Mills equations on a region. Two pulses can mark two paths perfectly while each three-level register separately looks random. A [second wave](geometry/beam.md#6-can-the-same-method-reach-both-blocks-and-the-relative-phase) produces the full $`S(U(2)\times U(3))`$ group from transport in spacetime. Two field components at one event generate all 12 directions. This is an existence result within a known class of gauge waves.

**Two fields can start exactly alike and accelerate differently.** In the [propagation test](geometry/propagation.md), a detector wave matches a vacuum gauge field on an entire initial patch and passes the vacuum equation at the center. Their electric signals still part ways. No regular choice of detector waves can reproduce these particular vacuum solutions beyond the initial slice. Singular choices remain open.

For an elementary example see [two pulses crossing](geometry/current.md#4-two-pulses-that-agree-separately-and-disagree-when-combined). Each pulse alone obeys the vacuum field equation. During overlap a detector driven by two scalar waves gives a different answer from the freely propagated sum. The [two-path experiment](geometry/signal.md) gives a second operational test. Both are predictions for designed models.

**Can all 24 wave polarizations travel?** A [counting argument](geometry/rays.md#a-limit-even-for-singular-realizations) closes part of the remaining gap. Any singular realization of these examples with at most 36 scalar settings would miss at least one polarization in almost every direction. A regular detector can admit every amplitude at the start. With suitable initial motion, none can continue according to the vacuum transport law.

**Matching a field and its slope does not determine the force law.** The [wave-map theorem](geometry/current.md) shows that either five-level comparison can fit the curvature and all first covariant derivatives consistent with the Bianchi identity at finitely many simultaneous points. At the same curvature the effective current can take any value. Requiring every unconstrained wave solution to yield a vacuum field would force the comparison to be flat.

**Measurement resolution matters.** In the continuum model, exact point samples can cost arbitrarily little total setting energy. A [fixed-volume measurement](geometry/energy.md) instead has a quantitative energy bound. The added phase changes which calibration data are needed.

### What can be prescribed at one point?

**At one point, yes. Across a whole region, a restriction survives in the simplest metric model.** Let the detector's five internal states have a varying positive inner product as well as a moving division into two bands. Under a specified comparison law the [pointwise theorem and its limit](geometry/README.md) give two complementary results.

* All 72 real curvature components can be prescribed at a point, even on solutions of a chosen wave equation. An [exact integer calculation](geometry/check_geometry.py) certifies the key rank.
* Across a region one of the apparent setting variables is invisible to the connection. A count of derivatives rules out generic field profiles. This model presupposes spacetime and its linear waves are scalars.

**A single relative phase changes the regional result.** A [second comparison law](geometry/local.md) makes all 36 settings available. With freely programmed settings it can locally reproduce generic real-analytic paired connections in four dimensions. The number of independent setting functions meets the lower bound for this task. Its phase law is an added interaction. Imitating a field this way does not produce the equations that make the field move.

Two special cases sharpen the conclusion. Even without the added phase, the first law reproduces [every analytic connection on a three-dimensional patch](geometry/local.md#5-a-spatial-snapshot-works-even-without-the-extra-phase). It also reproduces [any smooth four-dimensional potential rotating a single internal plane](geometry/plane.md). The four-dimensional obstruction concerns general profiles.

The distinction between internal geometry and spacetime is essential. The original curvature identity does not involve a spacetime metric. Changing that metric alone leaves it intact. These tests separate the possibilities.

| What changes? | What can be learned? |
|---|---|
| [The transport rule remembers the resting measurement](ambient/projector.md) | Two symmetry-compatible interactions give opposite signs for the trace sum on the same motion. Both leave the earlier path records intact. Full five-level equivariance forbids both corrections. |
| [An independent internal connection gets a field equation](ambient/README.md) | A finite-energy solution on flat spacetime violates the old identity and marks two paths perfectly. In that example both registers separately look completely random. An integrated constraint remains on closed four-cycles. |
| [A Hopf four-sphere supplies an induced metric](metric/README.md) | Its metric is Einstein, but the embedding has zero physical first-order metric perturbations at fixed scale. Its positive signature gives no time direction. |
| [Two hidden levels in a larger flat detector](extension/README.md) | Two suffice and are minimal with smooth joint covariance and paired determinant conservation. The 16-setting construction still misses generic Yang–Mills solutions when their first curvature derivatives are tested. |

## From integer moves to detector rotations

[Two outer children](metric/densehopf.md) define a rational rotation assignment with dense image even on words that fix every arithmetic record. The same word gives [asymptotically independent rotations](metric/independent.md) for any finite list of distinct parents. The [finite group and moment bounds](metric/ratehopf.md) include an exact forward diameter of 13. With equal probabilities, [the 25-step calculation](metric/walkmix.md) controls the conditional mean for the root assignment. The separate C++17 program regenerates its rounding certificate.

A [second-moment calculation](metric/arrows.md) gives a signed area detectable after the initial mean has nearly disappeared. The norm threshold of 0.01 holds for all permutations from step 37.

[The joint spinor action](metric/spinlift.md) uses the same triangle group relations. Its smallest phase-controlling summary of the 168 records has exactly eight states. This assumes the prescribed rotations and allows reversible moves.

[Sharing the spinor correction](metric/cost.md) requires exactly $8^n$ labels for $n$ independently movable records. With three stations at unit separation the optimal ATG rate is $9/2$ per record in the stated tensor model. Jointly controlled pairs show why independent operation matters.

[Overlapping controls](metric/overlap.md) have a sharp minimum determined by the available membership patterns. Even the complete table of pair counts can be compatible with both extremes at five controls.

[Pure quantum record labels](metric/qray.md) need exactly $8^n$ dimensions for $n$ independent slots, with orthogonality forced at equality. [Overlapping controls](metric/qproj.md) admit a smaller quantum encoding. The proof gives an exact dimension formula and a projection attaining it.

[Reading the label](metric/decode.md) separates confident guesses from conclusive measurements. [Free auxiliary systems](metric/approx.md) have a separate exact dimension formula and quantitative error bounds for imperfect interferometer tests.

[Calibrated detector distances](metric/flat.md) have a sharp chord bound under the stated rotation symmetry. Equality at any nonzero angle forces a flat ball. [Rotating one triangle](metric/costsphere.md) gives an average test even without assuming pair symmetry. In the flat model, ten triple costs recover the ten distances among five settings. Testing all groups of seven suffices to check consistency on a four-sphere, even with an unknown radius.

[Near equality](metric/meanprobe.md) controls the relative root mean square error at every angle. [Worst-case error](metric/sharp.md) admits a power $1/6$ bound and a hidden-cap example rules out powers above $1/3$. A [fixed-depth construction](metric/orbitcost.md) approximates any rotation with forward moves while restoring all 168 records. The proof covers designed words and gives no mixing time for random ones.

[Exact wire recovery](metric/return.md) gives the optimum split for every triangle, even if the stations may borrow and return an auxiliary tensor. [Quantum filters](metric/filter.md) have a sharp success exponent with independent pair sources and no messages during preparation.

[How many exact measurements suffice?](metric/mesh.md) With freely chosen pair probes the worst undetected error scales as the inverse square root of the budget. Perfect agreement also forces an exact flat inner ball in the extension.

[Classical messages](metric/messages.md) make a perfect coherent label possible. [Pricing reliable preparation](metric/price.md) interpolates between the semiperimeter and the shortest spanning tree. The [individual-edge theorem](metric/frontier.md) gives the exact leading success exponent with all three capacities and the communication budget fixed.

[More than three stations](metric/many.md) gives the minimum spanning tree cost for certain preparation and a tradeoff with success and accuracy on the complete graph. For three stations, [separate sender budgets](metric/senders.md) change what can be prepared, even at a fixed total communication allowance.

[Who must speak on a ring?](metric/retained.md) gives the exact integer test on cycles and bounds for imperfect outputs. [Pricing one group of senders](metric/treebudget.md) gives an exact answer on **any graph** for certain preparation with integer capacities. A collection of spanning trees attains the minimum expected cost even on its worst run. The choice can depend on the group.

[Correction deadlines on trees](metric/deadline.md) give an exact success and accuracy tradeoff and the communication cost on a line. [The causal reach of a pair](metric/cones.md) fixes the first time of certainty on any connected network in this model. Every two stations can have overlapping pasts while the whole network still falls short.

[When the label comes from an unknown input](metric/encoding.md) gives the exact tradeoff between acceptance and channel quality on a tree. It also gives an interference test, including the case of imperfect basis readings. [Timing triangular returns](metric/optical.md) connects the semiperimeter formula to stationary optical geometry. A third-order timing effect reveals an unsigned rotation field. The clock rates matter for recovering tidal forces.

[Separate minima for all sender groups can miss a conflict](metric/simultaneous.md). Six sites suffice. For perfect deterministic preparation, [fractional spanning trees characterize the achievable rates](metric/excess.md) with simultaneous sender and link limits. The [underlying proof](metric/laminar.md) uses operator-valued Schatten norms. It does not establish exact finite rounding under all simultaneous caps.

[Noisy pair tests](metric/noisemesh.md) quantify what a finite mesh still certifies if each reading can err by $`\epsilon`$. A fixed set of nearby comparisons gives an upper bound of order $`O(n^{-1/2}+\sqrt{\epsilon})`$ with $n$ queries. The constants are conservative.

## Does gravity emerge?

[Allowing rotation of the detector relative to the spatial axes](metric/noncommuting.md) gives a ten-variable Hessian test for extra exact solutions. It detects every nonzero analytic correction built from the two stated commutator invariants, including examples invisible to diagonal histories and formal perturbations.

In the Ricci class, full target rotation symmetry on the Hopf four-sphere forces every nonzero analytic quadratic correction in the Einstein residual to allow a new linearized solution somewhere. [An algebraic proof](metric/riccihopf.md) covers up to six independent directions. [A test on expanding spheres](metric/blocks.md) removes the rank restriction. The statement concerns all local linearized solutions, including modes with no claim of stability.

[Prescribed backgrounds](metric/family.md) reveal every such analytic quadratic correction on all sufficiently late members of one sequence. [A construction for every finite subgroup](metric/finitehopf.md) shows how weakening the symmetry can defeat this test on the very same sphere.

[Exact equality of solution sets](metric/exactlaw.md) excludes every nonzero analytic correction depending only on the residual endomorphism. With a moving Hopf detector it also excludes arbitrary mixtures with detector scalars under an additional independent rotation and boost symmetry. The latter assumption excludes terms comparing the principal axes of the two tensors.

[All twenty components of curvature](metric/riemannlaw.md) are permitted if fourth metric derivatives are excluded from the metric equation. This leaves the same local equations up to a constant factor. Testing derivative order only on the original histories admits additional terms cubic or higher in the residual. Testing just the solutions to the linearized equations can miss [a quadratic term](metric/riccimodes.md) even with all original backgrounds and all perturbation orders.

[The full Ricci tensor test](metric/riccilaw.md) allows arbitrary smooth dependence on the ten Ricci components. Matching all original solutions forces any new terms, after normalization and closed forms, to vanish at least quadratically in the Einstein equation residual. Eliminating fourth metric derivatives on all histories removes those terms too.

**Can two different laws agree on every Einstein history?** [An action classification](metric/dynamics_test.md) answers yes when curvature enters only through the Ricci scalar. If the metric equation must stay second order on arbitrary histories, the ambiguity disappears up to normalization and a closed form. The [linear test](metric/branch.md) finds a scalar mode for a quadratic correction. A cubic correction can evade tests to all perturbative orders, even though the exact theory admits extra solutions.

**The model still assumes Einstein's equations.** Even complete knowledge of the setting and both gauge connections [leaves a continuous gravitational parameter free](metric/mass.md). It changes how far light travels. We [derive an extra symmetry](metric/rigid_base.md) in a class of orthogonal metrics and isolate an exception with two arbitrary tidal polarizations.

**The detector can gravitate once Einstein gravity is supplied.** An [exact coupled solution](metric/beam.md) includes the energy of the settings and the gauge field made from them. It permits both gravitational tidal polarizations to change independently while the detector and gauge histories stay fixed. Its transverse surface is incomplete. A general bound rules out nonzero radiation with bounded or finite transverse gauge energy on complete fronts under the stated assumptions.

The [metric reconstruction theorem](metric/reconstruction.md) gives a negative answer for a precise class of proposals. Two symmetry-preserving rules turn the same internal field into different light cones. More strongly, **no nonconstant smooth rule using only the curvature at one event gives an Einstein metric for every solution of the detector wave equation**. This includes rules defined only on an open set away from zero curvature.

Two detector histories can agree on the field, its slope and the vacuum gauge equation at an event, yet predict different gravitational curvature there. Additional dynamical constraints, an independent metric or other inputs could change the result.

**Why one plus three is possible.** The [first-order classification](metric/first_order.md) considers the setting values and their first derivatives directly. A Hermitian two-by-two block has one trace and three spatial components. Its determinant gives a Lorentzian metric where those components are independent coordinates. Under the stated assumptions every automatic vacuum metric of this kind is locally a reparametrization of a prescribed geometry. The full internal symmetry near a regular resting center then forces constant curvature in the Lorentzian vacuum case.

### Which spacetime symmetries follow?

**Can the shape be derived?** For [one compact class of preparations](metric/closed.md), an ambiguity between different associated settings forces the image to be a Clifford torus. The field equations still leave the winding number open. In the Clifford model [one family of light rays](metric/geodesic.md) permits a twisting alternative. A [test on curvature](metric/criterion.md) detects the condition on open sets.

**One symmetric torus can settle the entire question.** In an orthogonal product chart the metric coefficients on [one full torus](metric/one.md) force translation symmetry throughout, even without derivative data. When going around a circle applies a boost, [waves can hide from any finite number of derivatives](metric/boost.md). That example requires a negative cosmological constant.

**The linear approximation permits extra waves.** With both setting strains kept equal, [arbitrary finite sums of angular twists](metric/harmonic.md) solve the first-order equations. Every nonzero such sum fails the second-order test. The [horizon argument](metric/horizon.md) covers infinite sums under additional hypotheses.

Three stronger tests allow singular behavior toward a simple horizon. They treat [zero angular means of the shifts](metric/singular.md), [a finite longitudinal spectrum for those means](metric/mean.md) and [full spatial periodicity](metric/periodic.md). The conclusion is about the first variation of a family obeying the equations through second order.

**When do the symmetries persist?** In the orthogonal model on a full angular torus, [small smooth changes](metric/near.md) to a warped solution cannot break its translation symmetries while satisfying the equations. Two [sign tests](metric/tests.md) apply even to large changes.

**How much symmetry is too much?** Two commuting translations along the setting fibers are [impossible under a causality and growth condition](metric/fibers.md), including periodic geometries of the stated kind. With all coefficients varying along one setting axis, even a [small patch is impossible](metric/transverse.md).

**Which symmetries actually follow?** If two different Clifford angles solve the equations on the same spacetime and one family of light fronts follows constant settings, [the warped form is forced](metric/null.md) at zero or positive cosmological constant. The compact twisting solutions show why the light-front condition matters.

A [family with curl](metric/pell.md) admits unbounded orders of vanishing at an irrational boost rate. Its [recurrence](metric/ladder.md) is shared with the triangle tree.

With the boost free, [two sufficiently early powers](metric/early.md) force the recurrence in a sharp interval of couplings. Its [eight simplest triangle encodings](metric/words.md) cover 105 of 168 readings. Allowing larger lattice indices, [nine encodings cover all 168 and twenty can sample them uniformly](metric/orbits.md).

[Three observed powers](metric/spectrum.md) can fix the full list. [Infinitely many scattered matches](metric/sparse.md) force periodic spacing. [Loop measurements](metric/transport.md) fix the boost up to sign. Under a small change to the boost, [signals can disappear faster than any power](metric/detune.md) even when infinitely many solutions remain.

On the primitive square at the central coupling [one boost minimizes every power from the second onward](metric/order.md). A [uniform sampling theorem](metric/uniform.md) forces at least a quarter of the probability onto BB under the least possible index budget at 168.

[One scalar tidal history](metric/phase.md) recovers the entire normalized hidden wave up to reflection. [Two gyroscope axes](metric/flight.md) give sharp error bounds. For the first $N$ allowed powers, $N$ two-component samples are necessary and sufficient for exact recovery.

[Short-fall comparison](metric/select.md) gives a measurement criterion for the middle recurrence, with the boost length and direction free. For at least two unknown modes it minimizes the worst amplification of errors and has the smallest worst-case error for every noise level on sufficiently short intervals. The experiment prescribes a primitive square and $Kp=1/2$.

[Angular stretch and shear](metric/tidal.md) show the hidden powers one order earlier. In the [array comparison](metric/fleet.md), the launch advantage needed to overturn the optimal geometry changes sharply with the number of modes.

The [leading precision constant](metric/condition.md) resolves tied powers. [Varying the couplings](metric/coupling.md) can switch the best design when a third mode is added. The [covering degree](metric/degree.md) also matters. Eight sheets first allow powers one and two together.

[Focusing events](metric/focus.md) accumulate geometrically on tuned clock trajectories. Their spacing, the peaks between events, the tidal trace and the gyroscope drift obey a common relation. The error bound for nearby trajectories uses finite angle offsets.

[A shared node](metric/barrier.md) forces a finite end in at least one direction with arbitrary signed, even infinite, Pell mixtures on the full chart. Independent fair signs on an infinite tail give two finite ends almost surely. [One adjustment of the launch angle](metric/stability.md) preserves a singular fall under small profile changes near finite mixtures with all slopes negative. Missing the angle gives a power law for the tidal trace at departure.

**What happens at the boundary?** [Two corrections](metric/cutoff.md) separate the cutoff from first focusing. [A light ray returns at the cutoff](metric/fold.md). [Clock and frequency readings](metric/flash.md) give limits of $3/4$ and $5/4$ for different experiments. The [light ray's own focus](metric/rayfocus.md) gives $3/2$ using an affine normalization. The [numerical check](metric/rayfocus_results.txt) uses the lowest wave. A [complete observer](metric/echocontrol.md) in an unrelated metric can reproduce the single-return limits, even [inside a vacuum tube](metric/echovacuum.md). A [five-reading fit](metric/fit.md) matches arbitrarily many consecutive returns exactly in each finite experiment. A [two-return direction test](metric/axis.md) separates the original from every comparison with a common parallel null vector.

[The sharp limiting time window](metric/diameter.md) for a globally hyperbolic neighborhood agrees with the focusing ratio. [Unstable null orbits](metric/saddle.md) can depart at any prescribed odd order starting at three. [A sharp count](metric/manyfalls.md) gives at least 70 such positions if the first occupied weight is 99.

[The winding proof](metric/degenerate.md) gives a singular null and timelike fall for every nonzero global wave in the fixed Pell model without constant curl. [The generic result](metric/global_wave.md) also studies instability. [The pure-mode lifetime](metric/lifetime.md) decreases strictly near both extremes of the amplitude range. The first weak-wave correction has exponent $1/q$.

For up to $N$ unknown weights, [one tidal limit per run](metric/curvecount.md) needs $2N-1$ fixed strengths or $N$ adaptively. [One final choice](metric/curvemenu.md) retains linear accuracy on a finite dictionary. [Two limiting channels](metric/curvepair.md) give the strength derivative as well, with separate sharp counts.

[Two strengths with bounded error](metric/curvepure.md) can certify that a label is present with no cutoff, even for infinite mixtures. One run can be imitated arbitrarily closely at high labels.

[A curve of limiting tidal measurements](metric/curve.md) across wave strengths determines every positive profile up to dilation, including infinite mixtures. [A single lifetime test per high mode](metric/scan.md) detects its presence asymptotically under coefficient bounds with a sharp threshold in the leading formula.

[An infinite spectrum](metric/lifetail.md) can imprint the middle matrix recurrence on a family of clock lifetimes. A convex boundary gives an exact test for matching leading weak-wave deficits. Two spectra can agree at that precision with no shared high modes.

[Late oscillations](metric/subleading.md) distinguish the matched example. Even a schedule of timed threshold crossings is sufficient for pairwise identification under stated conditions. Extrapolating to unvisited regions can be unstable.

[The whole tidal record](metric/contact.md) cannot agree beyond every power of the remaining time for distinct bounded falls of equal lifetime, modulo reflection. For a bounded number of modes even a finite cluster of exact measurements at common elapsed times suffices under the stated bounds.

[A mixed-sign counterexample](metric/impostor.md) matches the lifetime and leading focusing and tidal statistics of a pure wave. Matching the marked geometry through order $d$ on the limiting orbit requires at least $d+2$ distinct weights across two different scaled lists, and this suffices for $`d\ge2`$.

[Two tidal limits](metric/stretch.md) give the mean and second moment of a distribution on the allowed modes when they share a node with all slopes negative. Its variance detects mixtures. A neighboring launch has a growing infinitesimal separation with an explicit exponent in the fixed model.

[Every nonzero global wave](metric/causal.md) in the fixed model has identical chronological futures on each null coordinate level of the unwrapped cover. Every event off the zero level lies on a closed timelike curve after the compact identification. A smaller region with a time function can retain a whole singular fall. [A compactness obstruction](metric/diamond.md) rules out global hyperbolicity even for neighborhoods of sufficiently late segments at shared zeros with negative slopes.

[Two normal launches at opposite nodes](metric/escape.md) give finite and infinite lifetimes in the same sinusoidal wave. Almost every finite mixture admits both incomplete null and timelike geodesics. The proof uses the full polynomial continuation of the spacetime.

[Seven normal launches with only their mean retained](metric/ring.md) determine the wave up to cyclic shifts, despite exact cancellation of most modes in the linear response.

The [joint limit for covering degree and duration](metric/joint_budget.md) quantifies the cost of larger tori. The [clock error bounds](metric/timing.md) include unknown drift. In the exact experiment the wave itself can reveal [proper time](metric/selftime.md), [alignment and common gain](metric/unaligned.md). A [two-launch placement theorem](metric/pair.md) explains when a seventh of a turn works.

[A ring of 49](metric/orbit49.md) resolves a phase ambiguity at proper-time order 138 when the first two modes are present and the third is unknown. The full mean recovers every smooth profile in the family. The first three modes require Taylor order 831 in the worst case, even with unknown higher modes. The [two-mode error law](metric/noise49.md) has exponent 1/49.

[A prepared moving reference](metric/device.md) changes the optimal accuracy of smooth cyclically invariant instruments. The bound depends on where the error enters. A continuous readout with a corner at zero evades the smooth limit.

[One bit of feedback](metric/binary.md) saves a sample with no loss in the optimal error powers at seven stations. Two modes require three adaptive readings and three modes require four. For two modes a continuous rule for the final time can fail even on exact data.

[Four fixed samples at 49 stations](metric/four49.md) suffice for the optimal two-mode error rate. Every triple of fixed times fails even with exact measurements. [Three adaptive times](metric/adapt49.md) suffice for exact recovery and two fail. [Noise bounds](metric/robust49.md) and [two explicit options for the third time](metric/menu49.md) attain the full-history rate.

[Four fixed readings or three adaptive ones](metric/few.md) are optimal for the first two modes at seven stations with exact data. The four evenly spaced readings retain the error orders of the full history. Adding the third mode raises the fixed count to five.

[Finite multimode recovery](metric/mean_noise.md) has sharp worst-case error exponents for three, five and seven stations. The proof allows higher-order products of different modes to enter the same coefficient.

### Reading curvature on a falling clock

**Moving sideways makes two arriving waves distinguishable.** With a fixed calibration, one observer can recover [the incoming shear profile](metric/pulse.md). A sideways component of velocity allows [two waves arriving together](metric/both.md) to be separated on a short interval, with both polarizations. With a bound on the first derivative of the shear, the best worst-case error scales as the square root of the measurement error. At rest, exchanging the sides can give identical measurements.

**[Seven sampling times are both sufficient and necessary](metric/seven.md)** for universal recovery with the specified curvature measurements in the unperturbed [twisting or warped family](metric/nine.md). A falling observer needs only ten numbers across the seven times. [Any six scheduled times can be fooled](metric/sampling.md#2-six-times-can-always-be-fooled). This count comes from the measurement equations. Its agreement with the arithmetic prime has no established explanation.

[See the two clocks](metric/crossings.md) that match at six times. The picture comes from a pair of freely falling observers with verified numerical bounds.

**Choosing the times changes the answer.** [Continuous feedback](metric/schedule.md) still needs seven alarms for every model. Five suffice with [exact discontinuous feedback](metric/choices.md), or almost surely for each fixed model with random times. Four can fail even with randomization. For bounded measurement errors [halving an already short window](metric/window.md) can cost a factor of 64 in the required precision.

**Even matching the initial spatial metric and overall expansion leaves two geometries.** Two [compact twisting solutions](metric/nut.md) with identical detector histories differ in how fast each direction expands. In the separate [pulse experiment](metric/drift.md) one freely falling observer can recover the angle relative to the shear, both effective couplings and the background constants, even with unknown initial velocity and cosmological constant.

### Learning a hidden orientation

**A signal that returns around the torus can supply the missing direction.** A [sharp limit on travel](metric/compass.md) shows when one observer can recover the orientation of the rectangular periods before the shear arrives.

**One freely falling observer can read the setting.** A [history of curvature](metric/edge.md) just after a gravitational pulse arrives recovers the hidden angle up to relabelling. Even [Ricci alone](metric/clock.md) works for a comoving observer. The inference requires an aligned preparation and ideal precision. If the shear orientation is also unknown, [only a relative angle survives locally](metric/edge.md#4-a-reference-that-cannot-be-removed).

**No compass or known pulse strength is necessary.** In the [expanding torus example](metric/scalar.md), a local measurement of the metric, the Ricci tensor and its first derivative determines two coupling combinations. At sufficiently short distances it also identifies the hidden class for a known compact period.

**How much data does it take to distinguish the hidden settings?** In the compact example [one calibrated curvature reading](metric/gap.md) distinguishes classes up to relabelling. [One gauge band](metric/angle.md) reads the labelled angle without a calibrated pulse amplitude. There is a [local extension to associated minimal surfaces](metric/surface_probe.md).

**A change in expansion can reveal a setting hidden from both gravity and gauge transport.** Keep the detector's initial position and velocity fixed. Give the surrounding space [slightly different expansion rates in two directions](metric/tilt.md). Even if that change starts [outside the observer's neighborhood](metric/remote.md), a pair of gravitational readings after the pulse arrives determines the hidden angle in a calibrated torus model. The proof covers small separations and short times.

**How much can the measurement records leave out?** When a Hopf setting varies in three or four independent directions, [one labelled gauge connection](metric/rigidity.md) determines it up to a common rotation. With two directions, [arbitrarily many different settings](metric/torus.md) can have identical spacetime metrics and identical gauge transport in both bands, even around every closed path. The number here depends on the imposed periods.

### Interference and spin comparisons

**A moving detector can hide a whole function.** [Two exact waves](metric/silent.md) keep the same spacetime metric even while their internal motion changes. Every polynomial scalar formed from spacetime and gauge curvatures and their derivatives agrees. A gauge measurement that retains the directions can read the missing function, including its sign.

**Comparing two paths can recover a hidden motion.** For [two families of waves](metric/wilson.md), traces in one gauge band reveal an arbitrary function that spacetime curvature misses. Two future-directed paths with the same endpoints suffice per comparison. The precision depends on how far the paths can travel.

**Can fast turns evade the marker?** With two angular controls at rank three and unrestricted longitudinal travel, [enclosing a small area quickly](metric/area.md) improves the rate for sufficiently permissive speed budgets.

**What if only the paths remain?** Discarding every outgoing spin still permits [precise interference measurements](metric/discard.md). [Two probes experiencing a common unknown phase](metric/pairs.md) can cancel that phase. A [continuous path marker](metric/distance.md) gives a fifth-root error law for Lipschitz motion and bounded travel.

**What if every route is recorded?** For the two null waves, the [shared spin experiment](metric/spins.md) can still recover the hidden motion. Each particle follows a predetermined path. Even the two groups can be prepared separately with shared random directions. [Loss of a whole probe](metric/loss.md) has a different effect, with sharp precision bounds even for unknown loss probability.

**How sharply can the probes turn?** When all endpoints stay away from the target time, a [bound on acceleration](metric/smooth.md) changes the fourth-root law for bounded speed into a fifth-root law for motion of bounded slope. A sequence of alternating short pulses gives the matching lower bound.

**How much does an imperfect path record cost?** In a [two-path experiment](metric/precision.md) with bounded angular energy, the error for a hidden motion of bounded slope scales as $N^{-1/7}$ with $N$ ideal binary measurements. Discarding a perfect path record wipes out that interference signal. Reading the marker jointly with the path can recover it.

### Recovering signs, angles and winding

**One observer can do the experiment.** With a [course change chosen after three readings](metric/parity.md), a fourth reading can recover the relative twist in a calibrated wave collision. Even if only the sign is wanted, three can fail. In one family [two straight sampling legs fixed in advance](metric/lines.md) can miss the sign however many readings they collect. The gaps concern uniform precision in the scaled experiment.

**A complete gravitational history can miss a winding number.** On the [Hopf four-sphere](metric/winding.md), separated preparations can have different integer degrees and identical spacetime metrics over an arbitrarily long finite interval if the setup is scaled up. Both gauge blocks are active. When the regions [begin to interact](metric/collision.md), two spatial Ricci measurements per neighboring pair can recover all relative orientations for a calibrated family. With a flux measurement [one event suffices](metric/event.md). Six fixed linear readings determine the relative twist, and any five can miss the sign in the limiting experiment. [Six observer velocities](metric/observers.md) suffice. With access to a stored tensor [four adaptive queries are optimal](metric/adaptive.md). An electric curvature derivative or an internal acceleration measurement can tell the preparations apart. A [closed cosmological example](metric/crossing.md) carries opposite unit charges through the two bands.

**When does gravity reveal every internal distance?** In the [Hopf inverse problem](metric/inverse.md), curvature determines the local distances below a sharp energy threshold. At higher energy even the curvature and its rate of change across an entire closed slice can match for two different internal geometries. [The second derivative must expose the difference](metric/shear.md) for full-rank strict preparations with the same circle winding in a homogeneous circle-times-sphere model. [Doubling one winding](metric/cover.md) can hide even that derivative. The third reveals the difference in a certified example.

**Can spacetime curvature tell us about the geometry inside the detector?** In a [two-pulse experiment](metric/section.md), every initial spacetime curvature component agrees while one tidal slope reads how strongly two generators fail to commute. Under ideal geodesic controls, weak experiments recover the local metric of an analytic wave-map target. Einstein gravity is supplied throughout. The gauge curvature is zero in this test.

**Gravity must be allowed to change the wave.** A [local contradiction in the spacetime equations](metric/feedback.md) rules out a differentiable rule that assigns a metric to every weak free scalar wave while leaving the whole wave unchanged. The rule can know the entire future and can break rotation symmetry. The proof uses a single setting direction after testing the response to arbitrary wave shapes. Coupled evolution remains possible.

**One exterior reading can reveal relative signs.** On an [outgoing light cone](metric/echo.md), changing the signs of separated spherical pulses leaves the mass profile unchanged. Their interaction with gravity gives an exterior observer a curvature signal that can distinguish every relative sign in a calibrated family. The required precision grows exponentially. This effect already occurs for an ordinary self-gravitating scalar.

**Can the same experiment read angles?** In a [train of scaled pulses](metric/angles.md), varying the common strength determines every pairwise angle through five pulses. Six can give the same reading at every strength despite different angles. [Watching the curvature change](metric/movie.md) solves the ambiguity for any finite number of separated pulses at one sufficiently weak strength. The measured difference scales as the sixth power of amplitude.

**A snapshot misses signs that the next instant reveals.** The [long interior construction](metric/interior.md) fits arbitrarily many fixed-size signed gauge experiments inside the same exterior mass and radius by increasing proper volume. For each arrangement all sign choices give identical initial spacetime curvature. Its first time derivative reads them locally. The construction assumes the Einstein equations and makes no claim of access from infinity.

### Energy, response and evolution

**A local recipe fails an energy test.** The [long-range bound](metric/tail.md) covers detector formulas of every finite derivative order near flat rest. A compact disturbance with positive energy needs a gravitational tail reaching arbitrarily far. Even unlimited causal memory fails under the response bounds in the note. This leaves room for independent geometry and genuinely nonlocal constructions.

**Can gravity alone reveal what the detector hides?** In the [gravitational initial-data test](metric/gravity.md), one change of the surrounding geometry works for a whole sphere of hidden settings. The starting spatial geometry, its velocity and the spacetime curvature tensor at the event agree across the family. Three components of the second derivative of scalar curvature distinguish the settings. This is an exact local result under a supplied Einstein action and a specific preparation.

[Two crossing light waves](metric/light.md) can supply the same responses in a different experiment. A source-free Maxwell probe couples to the settings only by gravity. Three choices of incoming waves yield a local curvature signal. This requires controlled packets and multiple readings. Sensitivity at laboratory scales is unknown.

**One scalar can distinguish an entire sphere of hidden settings.** The [active measurement test](metric/probe.md) changes the strength of one interaction and reads the response of the same gauge scalar. Three ideal real readings suffice with calibration and two cannot. Five suffice with an unknown coupling ratio and common gain in compact positive ranges. The scalar starts at zero on every background. Two added incoming waves can supply the drive at mixed perturbative order.

With access to more components, [one axis is enough](metric/axial.md). Three response matrices at fixed timelike arguments determine all twelve shifted axial speeds, including repeated values. This requires multiple drive and readout channels.

**Can identical gravitational and gauge fields hide different physics?** In the [wave-speed test](metric/characteristics.md) a continuous family agrees in the full gauge connection, spacetime geometry and stress throughout a region. At one event a disturbance against the beam can carry 14 independent light-speed gauge amplitudes on one history and 13 on another. Every axial speed misses one sign. A [second spectral measurement](metric/characteristics.md#6-one-direction-misses-a-sign-that-a-second-measurement-recovers) recovers it for any positive coupling ratio. These beams admit locally causal evolution.

**Is evolution always predictable?** The [expanding solutions](metric/cosmology.md) give counterexamples. One phase rule can lose real wave speeds even while spacetime curvature decreases toward zero. Even the original law can cross into trouble with arbitrarily little total initial detector energy. These are limits of the proposed equations.

Continue to [the two-band detector](README.md#what-if-the-detector-moves-too) or [run the checks](README.md#reproduce).
