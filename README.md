# ABC-168 · Symmetry, measurement and gravity

**[Bianchi I rank-26 preprint](paper/Bianchi-I-rank-26.pdf)** by Alexander Eastwood · [Zenodo, version 1](https://zenodo.org/records/25620692) · [DOI 10.5281/zenodo.25620692](https://doi.org/10.5281/zenodo.25620692)

[Worked example](paper/Bianchi-I-rank-26.md#a-worked-example) · [BibTeX](paper/Bianchi-I-rank-26.bib) · [LaTeX](paper/Bianchi-I-rank-26.tex) · [Reproduce the calculation](rank/covariant519/README.md) · [Prior work and search limits](rank/covariant519/PRIOR-WORK.md)

For the linearized determinant system of Eq. (5.19), with vanishing reality multipliers and a common real volume form, the following holds on the stated positive anisotropic backgrounds. For each nonzero real spatial frequency, 26 independent constraints leave ten directions. All ten are changes of coordinates or internal frame. The third time derivative of metric reality is necessary exactly along an eigendirection. This AI-assisted preprint has not been peer reviewed.

**[How long can one standing wave imitate Einstein gravity?](rank/selection/polarized/README.md)** In a periodic de Sitter model, a single linearly polarized wave distinguishes the Einstein action from each alternative in the specified analytic class at a calculable order. For a determinant-squared correction, a real light cone survives through order six and fails at seven. This AI-assisted working note includes [reproducible checks](rank/selection/polarized/README.md#reproduce-the-component-checks) and a [comparison with prior work](rank/selection/polarized/prior-work.md).

**[Can real waves select Einstein gravity?](rank/selection/README.md)** One pattern of two perpendicular standing waves fixes the local action in a specified analytic chiral class if it admits a formal continuation to every amplitude order with a real light cone. Convergence is a separate question. The [finite-order theorem](rank/selection/cone.md) explains how much each order fixes. [Counterexamples](rank/selection/limits.md) show why weaker tests can miss alternatives.

**[Standing-wave test on de Sitter spacetime](rank/standing/README.md)** · Both the determinant model and Einstein gravity admit a second-order correction to the same linear wave. At cubic order the determinant model fails the metric reality condition for every temporal phase of this wave. Einstein gravity passes. [Derivations and five reproducible checks](rank/standing/README.md#reproduce-the-checks) accompany this separate working note.

**[How close can the wave come to passing both tests?](rank/standing/bound/README.md)** With the spatial constraints imposed, the minimum combined size of two normalized cubic terms has order $p^{10}$ near zero and $p^8$ at large $p$. [Lean checks the scalar estimate](rank/standing/bound/WaveBound.lean). A separate calculation shows what fails if the spatial constraints are dropped.

[Read the four-page summary (PDF)](paper/ABC-168.pdf) · [LaTeX source](paper/ABC-168.tex) · [Proofs and checks](RESULTS.md)

**[Open the public explorer](https://abc-168.awake-rose-7336.chatgpt.site/)** · [Try the notebook](https://abc-168.awake-rose-7336.chatgpt.site/#notebook) · [Try two waves](https://abc-168.awake-rose-7336.chatgpt.site/#wavepair) · [Compare three lights](https://abc-168.awake-rose-7336.chatgpt.site/#contrast) · [Start with two marbles](https://abc-168.awake-rose-7336.chatgpt.site/#marbles) · [Read the short explanation](START-HERE.md)

**[Download the interactive explorer](https://raw.githubusercontent.com/AlexanderEastwood/abc-168/main/docs/index.html)** · Save [the single HTML file](docs/index.html) and open it in a browser. Try the triangle moves, compare detector memory, test your readout, drag a station to change its sharing cost and set a deadline for seven stations. All experiments run offline.

**Can three moves on right triangles tell us anything about physics?** The arithmetic gives a precise way to keep track of 168 states. Two proposed experiments favor that record. The harder question is what a detector can learn about a system while both of them move.

This is an exploratory, AI-assisted research note with reproducible checks. The 168-state candidate was known before these tests were designed. The results are conditional mathematical statements. They carry no claim of experimental confirmation, peer review or priority.

[Arithmetic](#why-study-168-states) · [Double slit and symmetry](#what-if-the-detector-moves-too) · [Gravity](#does-gravity-emerge) · [All geometry results](RESULTS.md) · [Reproduce](#reproduce)

## What we found

**[No nonvacuous blockers for (11,q)](arithmetic/farey-growth/README.md).** For prime q ≥ 127, every eligible squarefree multiplier that leaves room for a comparison in the three-step Farey walk window permits a strict reversal. The exact test is F(R) > 19/24. At (11,13), the product 17 × 19 blocks despite admitting comparisons. [Lean theorem](arithmetic/farey-growth/proof/Growth.lean) · [Counterexample](arithmetic/farey-growth/proof/SmallCounter.lean) · [Checks and AI disclosure](arithmetic/farey-growth/Verification.md)

**[Changing one prime fills the gap](arithmetic/farey-pairs/README.md).** In the same three-step Farey walk window, minimal blockers of sizes 3, 4 and 5 are impossible for (7,11) and all occur for (7,17). The original ⌊q/20⌋ bound for (11,q) is superseded by the full criterion above. [Lean comparison](arithmetic/farey-pairs/proof/PairChange.lean) · [Growing lower bound](arithmetic/farey-pairs/proof/PairFamily.lean) · [AI authorship and verification](arithmetic/farey-pairs/Verification.md)

**[Why three, four and five are missing](arithmetic/farey-blocks/README.md).** For the specified three-step Farey walks, a minimal set of primes blocking a reversal can have size 1, 2 or any size from 6 onward. Five divisibility checks decide every case through size five. [Lean classification](arithmetic/farey-blocks/proof/BlockClassification.lean) · [Proof of the gap](arithmetic/farey-blocks/Classification.md) · [AI authorship and verification](arithmetic/farey-blocks/Verification.md)

**[When a fourth digit changes the distribution](arithmetic/farey-walks/README.md).** For odd levels, the three-step distance to uniform tends to one and the four-step distance to zero exactly when the least prime divisor and the sum of the reciprocals of the distinct prime divisors both diverge. [Preprint](arithmetic/farey-walks/Farey-walks.pdf) · [Lean proof](arithmetic/farey-walks/proof/Transition.lean) · [Large numerical checks](arithmetic/farey-walks/checks/challenge_transition.txt)

**[When the Farey spectrum formula works](arithmetic/farey/README.md).** For coprime factors above two, the two extra roots give the full spectrum exactly when each factor is an odd prime or 4. The correction changes two tabulated spectra. A separate error affects random-walk estimates, while the Ramanujan list survives. [Paper](arithmetic/farey/Farey-products.pdf) · [Lean](arithmetic/farey/proof/README.md) · [Impact](arithmetic/farey/impact/README.md)

**[Exact minimum for every periodic square grid](arithmetic/radon/composite/README.md).** At 24 × 24, lag one, 168 of 192 distinct Radon energies suffice. No fixed linear decoder can use 167, even for binary images. Each missing score in this example is a signed sum of seven retained scores. [Lean theorem](arithmetic/radon/composite/Main.lean) · [Calculator](arithmetic/radon/composite/minimum.py) · [Decoder](arithmetic/radon/composite/decoder24.py) · [Separate Farey spectrum counterexample](arithmetic/radon/composite/farey-note.md)

**[Exact minimum for all odd prime powers](arithmetic/radon/prime-powers/README.md).** At side 625 and lag one, keep 156,996 of 187,500 distinct periodic Radon energies and recover the other 30,504 by addition and subtraction. Even on binary images, no fixed linear decoder can use fewer real features. [Lean](arithmetic/radon/prime-powers/Main.lean) · [Decoder](arithmetic/radon/prime-powers/decoder.py) · [Prior work](arithmetic/radon/prime-powers/prior-art.md)

**[8,232 distinct image scores have linear rank 7,560](arithmetic/radon/README.md).** For 343 × 343 periodic images, lag-seven differences of line sums give 8,232 distinct energy functions. A fixed linear decoder needs at least 7,560 real features even on binary images. [Lean proof](arithmetic/radon/Main.lean) · [Reconstruction](arithmetic/radon/Fold.lean) · [Prior work](arithmetic/radon/prior-work.md)

**[Two records recover the entire family](arithmetic/tables/README.md).** At any odd prime power, two members of a finite family of at least two compatible ABC records determine the rest on the reachable orbit. Each record must retain the triple modulo the prime and update independently under each move. For the triple modulo 49 plus direction modulo 343, the [optimal pair](arithmetic/tables/Optimal.lean) uses 2,352 dense rows versus 8,232 in one table. Let one record forget the triple modulo 7 and 1,568 rows suffice. [General Lean proof](arithmetic/tables/Family.lean) · [CPU benchmark](arithmetic/tables/benchmark/README.md) · [Calendar application](arithmetic/tables/calendar/README.md)

**The arithmetic and gravity questions are independent.** The triangle moves give an exact finite record. Choosing 168 requires a criterion. The gravity calculations start with a connection, a spacetime model and a reality condition. No implication from the record count to a gravitational law has been established.

**Can geometry arise from points?** [Three points moved together](arithmetic/frames.md) distinguish 343 configurations over the field of seven elements. One point distinguishes seven. With a particular adjacency rule, [three partially recorded vertices](arithmetic/triangles.md) recover every digit of a compatible face modulo 49. This gives a finite geometry without assuming spacetime. The [Lean proof](arithmetic/Guide.md) verifies the underlying record classification and counts for every odd prime power.

**Does higher precision give continuous spacetime?** [Exact digits](arithmetic/precision.md) alone give no continuous path between different readings. With an added short-step rule and a choice of scale, [one compatible encoding](arithmetic/bridge.md) preserves every odd-prime residue on a dense set of events. [Counting intermediate events](arithmetic/intervals.md) recovers a flat 2+1 clock under the same spacing condition. The encoding cannot extend additively to the whole real continuum.

### Five results worth checking

| Question | Result and evidence |
|---|---|
| What does seven mean? | [Cayley–Hamilton and the finite records](arithmetic/README.md) explain the coefficient seven from a trace of six. Direct enumeration gives 168 mixed records and 1,176 full triples at 49. |
| Does seven win independently of the score? | [No. An exact comparison](response/README.md#what-if-we-compensate-for-crowding) reverses the ranking of seven and eleven when we compensate for packing more rates into the same interval. The raw-gap optimum has a written proof. |
| What does ATG contribute? | [Sharing a measurement record](metric/cost.md) costs $9n/2$ in the specified unit-triangle model for independent controls. [Joint controls](metric/overlap.md) can change the number of directions needed. The bounds use a written argument and finite checks. This cost has no physical units of energy. |
| Can the modified theory admit a real anisotropic solution? | [Five-page calculation](paper/Bianchi-I.pdf) · [LaTeX](paper/Bianchi-I.tex) · [Detailed proof](metric/onshell.md). A homogeneous family appears to satisfy the chiral determinant equations. Exact polynomial checks support the calculation. Its interpretation needs independent review. |
| Can weak waves select the Einstein action? | [A conditional argument](metric/waverigidity.md) imposes an ability to combine real first variations near de Sitter space. Its analytic steps are in prose. The script checks supporting algebra only. |

**The gravity question for review.** [Herfray, Krasnov and Shtanov](https://arxiv.org/pdf/1510.05820#page=12) already discuss exceptional real solutions. The specific issue is how the example fits the inference after [Krasnov and Mitsou, Eq. (5.66)](https://arxiv.org/pdf/2012.05706#page=29). A special solution need not admit arbitrary perturbations. The [real Lorentz group analysis](https://arxiv.org/abs/2106.05803) studies a different field content.

**What does a spatial perturbation leave free?** [Test a ripple](https://abc-168.awake-rose-7336.chatgpt.site/#ranktest). In our [linearized Bianchi I system](rank/ranks-review.md) at a positive anisotropic diagonal event, every nonzero real spatial frequency reaches rank 26 on 36 complexified columns. The ten remaining directions are precisely the [transported generators](rank/transport.md). We take successive time derivatives of the metric reality conditions at that same event. The [sharp uniform bound](rank/README.md#how-soon-is-26-reached) is three derivatives, needed exactly for waves in a single normalized eigenspace. [Permitted multiplier variations](rank/multipliers.md) leave the result unchanged. The physical interpretation still needs independent review.

**Can a small ripple survive in an exact solution?** In the specified determinant theory on a fixed three-torus, the [smooth local argument](rank/smooth.md) says no near a positive anisotropic background, provided the solution stays close in sufficiently many derivatives on a time interval. A choice of clock, spatial coordinates and internal frame makes the fields spatially uniform on a shorter interval. The [remaining solutions](rank/normal.md) depend locally on ten real constants when the three periods are marked. These constants describe homogeneous histories. They are unrelated to the ten coordinate and frame directions per nonzero wave vector. A [sharp example](rank/blockloss.md) loses five spatial derivatives in the linear estimate even with exact canonical and gauge constraints. At the second time derivative, the original rank is [24, 25 or 26](rank/README.md) depending on the wave direction and the background. Across [all eigenvector directions](rank/axialcondition.md) the sharp spatial loss is two, three or five. This is separate from the three time derivatives used to test rank. For [one background](rank/oblique.md), shifting the wave vector one lattice step sideways changes the loss from five to two, even as its direction approaches the axis. The [fixed cone estimate](rank/cone.md) shows how far this quadratic growth persists. At these entries the [global estimate](rank/directions.md) covers every direction. Rotating the same cubic torus relative to the background can lower the optimal loss [from five to two and a half](rank/rotation.md). For [almost every orientation](rank/typical.md), loss strictly above $5/2$ works and $5/2$ itself fails. Our [improved sufficient bound](rank/four.md) is still very large. These arguments await specialist review.

**What can we show directly for parameter families?** Under the [formal and analytic family assumptions](rank/formal.md) on a three-torus, one can remove all spatial variation order by order. For a jointly real analytic family this works for the actual fields near the given solution. The result uses the specified determinant model and a free choice of coordinates and internal frame. [Six-page note](paper/Bianchi-I-analytic-families.pdf) · [LaTeX](paper/Bianchi-I-analytic-families.tex) · [Explore the rank tests](https://abc-168.awake-rose-7336.chatgpt.site/#ranktest).

**Does the minimum record cost tell a signal how to move?** The [same four-slot tensor](metric/routing.md) admits both a stationary signal and a moving signal at cost 18. Keeping every independently addressed control available up to relabeling rules out spreading. Keeping only simultaneous control symmetry allows one difference to affect three outputs.

**Even a fixed set of controls can leave routing undecided.** In [one 19-slot device](metric/jointticks.md#what-if-the-stations-must-use-available-controls), two optimal 33-bit choices have identical sharing cost. The summaries allow visits to six versus four addresses. Requiring [updates of the full record and spinor system](metric/lifts.md) cuts both maxima to two. In a [fourteen-slot example](metric/lifts.md#fourteen-slots-where-the-difference-survives-lifting), the full system permits cycles of four versus three even though the summaries have the same cost and permutation group. [Fourteen slots are minimal](metric/unrestricted.md) for this difference between two cheapest selections on one device in the model. An [eight-request test](metric/robust.md) rules out moving the exceptional address with arbitrarily small error. A [finite exchange test](metric/finite.md) has an attained minimum distance of $2\sin(3\pi/49)$. For [ten related tests](metric/jointarc.md), separate implementations can all stay below 0.65 error. One shared implementation must incur at least 0.867 on some test. With an [initially blank workspace](metric/blank.md), seven dimensions suffice for arbitrarily small error and twelve are needed for exact matching. Two [reversible apparatus dynamics](metric/program.md#preservation-leaves-the-motion-undecided) preserve the same symmetries and make different records. [Compare a stationary and a moving signal](https://abc-168.awake-rose-7336.chatgpt.site/#routing) or [try an event-counting clock](https://abc-168.awake-rose-7336.chatgpt.site/#digitclock).

**What state does a detector motion cost select after measurement?** [Try the two-path detector](https://abc-168.awake-rose-7336.chatgpt.site/#readout). Two [fastest detectors](metric/fast.md) can agree on every pointer reading and leave measurably different data. If the readout basis is free, [minimizing the average squared speed](metric/action.md) selects the usual projection rule for a perfect binary measurement and gives an explicit rule for noisy answers. That uniqueness has limits. With a [conserved energy and a restricted readout](metric/exchange.md#perfect-answers-can-conceal-different-data-changes), two equally cheap detectors can both be perfectly repeatable and still change the data differently. In a noisy two-path example, [sorting the trials by answer](https://abc-168.awake-rose-7336.chatgpt.site/#sameanswer) reveals a difference that disappears when the answers are pooled. The cost and the question asked are extra assumptions. We have no derivation of gravity from this principle.

**What changes when the apparatus must move with the labels?** [Try the three moves](https://abc-168.awake-rose-7336.chatgpt.site/#levels). In a model with distinct energy levels, [eight answers need 14 occupied levels](metric/levels.md) to reach the lowest cost. Requiring the whole motion to respect A, B and C raises this to [28 for one direction and 448 for two](metric/orbit448.md). The final readout may mix energies. A separate [local detector experiment](metric/localread.md) shows why the strength and duration of interactions matter. Neither argument derives physical space from the arithmetic.

**Can using more energy levels make the detector smaller?** Yes, within this model. Counting the whole detector gives [64 dimensions for one direction](metric/fullpointer.md). With two directions, [the smallest initial support](metric/tradeoff.md) uses 448 energy levels in a space of 5,120 dimensions. Starting on 938 levels reduces the minimum total to 4,224. If the controls must preserve energy too, [states must share energies](metric/energyblocks.md). These constraints come from the chosen measurement model.

**Would identical readings mean the system was left in the same state?** [Recombine two paths](https://abc-168.awake-rose-7336.chatgpt.site/#signs). With an energy-respecting reader, [two optimal detectors](metric/caprule.md) can agree on the probabilities of every answer for every input. They implement the independent label moves differently. Fixing the apparatus action fixes the state rule at the bound. Start with equal waves in two cells of the same row. Selecting the first cell as the answer keeps about 39% of trials. The chance of returning to the initial superposition among those trials is 64/113 for one detector and 49/113 for the other. This is a prediction inside the model.

[Read the evidence guide](RESULTS.md#how-to-read-the-evidence) · [Run the checks](#reproduce)

<details>
<summary>More results on detectors, geometry and waves</summary>

**What can two detectors do together?** Give two copies of a device a pair of qubits that may be entangled. In one [transport test](metric/parallelclock.md) this selects a unique rule for each copy. In a different test [a shared coin can beat every pair of independent detectors](metric/coin.md). The coin sometimes tells both devices to erase the input. Designing the experiment to minimize the worst error can reward losing information.

**How much does a private notebook change?** On a single trip, a paper record and a quantum record give the same best error. Require the device to work on every leg of a trip and [they come apart](metric/notebooktime.md). For a turning boost the extra error can scale with the fifth power of a short trip’s duration with a notebook. A quantum reference detects a discrepancy at the third power. The notebook advantage requires giving up some information in the qubit. We still have to specify what the receiver should reproduce.

**Five directions and a missing bit.** For one local test of free fall, [five carefully chosen velocities suffice](metric/fiveclock.md). The triangle word AABC gives a design at two speeds. We can also [use a single speed](metric/launchcube.md). The test only becomes sensitive to the clock scale at [third order in the trip duration](metric/clockerror.md) when a detector tries to match the best possible qubit transport with a private quantum reference. In a different experiment, [forgetting one common momentum choice](metric/sharednoise.md) can leave a lasting error even when independent errors disappear. Neither result tells us which detector nature must use.

**Cut a trip in half.** A [test of consistency](metric/routeclock.md) asks if the best way to carry a qubit over a whole trip is also best on each leg. With a private record, five carefully chosen launch directions at each event suffice to fix the clock scale up to a constant on a specified curved Einstein background. This assumes a device that optimizes the same task on every interval with no hidden memory. [Carrying momentum](metric/movingprobe.md) gives an explicit way for spin information to survive without that assumption. [Carrying the blank register](metric/flavorflux.md) can also change what a copying experiment tells us.

**What changes if a detector keeps a record?** For a proposed spinor transport, we can [calculate the best possible accuracy](metric/boostcost.md). A single untouched bit raises the minimum error for a nontrivial boost with no discards. Requiring the same guarantee with a quantum reference changes which device is best. In a [free-fall test](metric/spinclock.md), matching six relative readings for four states would fix the physical clock up to a constant on the real Einstein branch. The result depends on how the detector moves and which transport it tests. The [ABC controls](metric/spinrays.md) can steer these probes with an extra orientation bit at three. This test does not select 168.

**Start the waves far enough apart.** A [stronger test](metric/conformalphase.md) starts with [separate incoming pulses](metric/preparation.md) and asks for smooth, real solutions through their meeting that approach the undisturbed background as the pulses weaken. This local requirement selects the Einstein action in the same analytic class even if we only specify which directions light can travel. Six differently shaped inputs with freely adjustable mixtures suffice. We still have to [choose which clock to use](metric/realscale.md). A separate [detector test](metric/wavescore.md) shows what the measurement assumptions can establish on their own.

**What if we can turn on two weak waves together?** We found a [conditional route to the Einstein action](metric/waverigidity.md) that needs no comparison of detector scores. Every candidate in our analytic class allows the same [individual waves](metric/commonwave.md). Require a real spacetime and the freedom to combine their first effects near de Sitter space. Eight fixed wave families with freely varying mixtures are enough. The [simplest example](metric/wavepair.md) takes just two waves to rule out the determinant alternative. This argument starts with a stationary chiral field and a class of metric prescriptions. We have no derivation of those assumptions from ABC or information preservation.

**The same arithmetic appears twice.** The middle triangle move acts on the sum of the legs and the hypotenuse by the matrix below. In [one gravitational wave model](metric/ladder.md), it also generates the allowed wave labels. The initial vectors differ. Multiplication by the same Pell unit explains this recurrence.

```math
T=\begin{pmatrix}3&4\\2&3\end{pmatrix},\qquad
I_2+T+T^2=7T,\qquad
\binom{q_n}{m_n}=T^n\binom{1}{0}.
```

The first three wave pairs are $(3,2)$, $(17,12)$ and $(99,70)$. The identity helps explain a short return modulo seven. Keeping the triangle modulo seven and its direction modulo 49 gives $`8\times7\times3=168`$ records. The arithmetic alone leaves other choices open.

**A beam scanner can need exactly 168 records.** To read curvature at one event, aim along two arcs on the sky. A [sixteen-direction experiment](metric/skyrecord.md) works with the word CCCCCCAB repeated twice. At one stop, changing the stored direction from modulo 7 to modulo 49 lets the scanner tell two visits apart. The remaining uncertainty is a rotation between the electric and magnetic parts of curvature. Change the rule from one lap to two per arc and [12 records suffice for the same task](metric/skyrecord.md#allowing-one-more-lap-makes-12-states-optimal). The number 168 depends on how the scanner operates. Try **What can one extra digit reveal?** in the explorer.

**Let the first nine beams decide where the next one goes.** Reading curvature up to phase takes [16 fixed directions or 10 with feedback](metric/skyfeedback.md). To guarantee that reconstruction error falls at least as fast as the error in the measured coefficients, [13 adaptive directions are necessary and sufficient](metric/skyfeedback.md#3-linear-accuracy-requires-extra-directions) on a fixed range of nonzero curvature amplitudes. These counts refer to the leading change in beam area over short distances. The [cost of measuring those coefficients](metric/rawarea.md) depends on how quickly curvature varies. Try the feedback experiment in the explorer.

**Two fields can agree in every plane.** In the [gauge interference experiment](metric/gaugesky.md), measuring two loops separately can miss the difference. Measuring them in sequence reveals a sign. If every planar reading for a smooth SU(2) field equals a squared area for one positive metric across a region, that metric must be Einstein with nonzero scalar curvature and one vanishing half of its Weyl curvature. This is a condition on the internal geometry. The area rule is an extra assumption, and the spacetime metric remains separate. Try **Can two gauge fields look identical?** in the explorer.

**Which records become permanent matters.** Run the same [three-mode quantum experiment](metric/gaugechannel.md) many times. If the instrument responds differently to different modes, keeping each outcome separately limits the protected input to one qubit per use. Keeping only a total count while the alternatives stay coherent allows nearly the full three-level rate. Once the records are classical, a different question arises. How many labels preserve all evidence about a control setting? For four binary readings the answer can be [5, 15 or 16](metric/flagcost.md). Try **How many records tell the same story?** in the explorer.

**Two separate tests narrow the choice of gravity law.** Imagine brightening one detector mode a little, then brightening the other two instead. Compare the failures as you change the brightness. In a specified family of complex field theories, this [weak measurement test and a count of possible wave amplitudes](metric/nullscore.md) together pick out Einstein’s action near a symmetric starting point. A [clock experiment](metric/phaseaction.md) gives stationarity a physical interpretation if we require the clock to resist random disturbances. The tests assume a light cone, a type of field and a specific coupling to a clock. Why nature would meet those conditions remains open.

**Can the tests be made less arbitrary?** The wave requirement can be checked on [solutions of each candidate’s own equations](metric/onshell.md). In their leading equations at a point it prevents [shorter waves from amplifying without bound](metric/wavebound.md). We found two further ways to distinguish the remaining candidates. One asks a detector to treat [a filter and its adjoint](metric/contrasttest.md) alike. The other asks whether [two weak spatial disturbances can occur together](metric/metricreality.md) in a real spacetime. Both routes have additional assumptions.

**One way to score information loss gives a known action for gravity.** Prepare a three-level state, let the detector record a bit and try to restore the state. For any fixed rotation-invariant ensemble, the leading loss in a [single-trial overlap test](metric/recordaction.md) gives the same field equation as a known Riemannian gravity action **if we require its integral to be stationary**. A different information score gives different dynamics. Neither stationarity nor the physical time direction follows from protecting records.

**Which prime gives the right test?** Ask the triangle moves to reproduce every one-use overlap score for a uniformly chosen three-level pure state. With [fixed unitary or antiunitary moves](metric/arithscore.md), the complex test selects seven among odd primes, while the real test selects five. The complex test needs only 24 distinct states. The higher digits in the 168 records add no information to this score. Both tests give the same stationary equation, so that equation alone cannot choose between them.

**Even all the clocks in a finite network can miss a gravitational wave in a scalar theory.** We constructed [two spacetimes](metric/recordshadow.md) with the same gauge transport everywhere, the same light cones and matching clock histories at every station. They can have different tidal forces in between. A [local horizon calculation](metric/recordhorizon.md) identifies an extra law that would connect the measurements to spacetime curvature.

**An area reading leaves the time scale open.** Even complete gauge transport and the light cones can agree in an expanding and a contracting spacetime. If we impose the Einstein equation with known coupling and the gauge stress is nonzero somewhere, [two clock rates suffice](metric/gaugelight.md) to fix the labelled metric under the exact data assumptions. This result uses the gravitational law as an input.

**A pair can remember what each part forgets.** In one [two-path experiment](geometry/beam.md), neither register alone reveals which path was taken. Together they reveal it perfectly. The experiment supplies the detector coupling.

**Two gravity laws can agree on every original solution.** Write $G$ for the Einstein tensor, $S$ for the original matter stress and $`L_0`$ for the original Lagrangian. One example of an alternative law is

```math
\mathcal E=G+\Lambda g-\kappa S,\qquad
L_{\rm alt}=L_0+\lambda\big(\mathrm{tr}_g\mathcal E\big)^3 .
```

On the original solutions $`\mathcal E=0`$. The added term can [hide from perturbation tests to every order](metric/branch.md) while allowing extra exact solutions. A [classification theorem](metric/riccilaw.md) explains what rules these alternatives out in a specified class. We still assume Einstein gravity in this test.

**A clock can see what curvature summaries miss.** In the same model wave, [two free falls](metric/escape.md) can last for radically different amounts of time. One clock falls forever. The other encounters unbounded tidal forces in finite time. [Causality limits](metric/causal.md) make it important to distinguish this mathematical example from a model of our universe.

</details>

## The experiment in one picture

Imagine a dial with seven positions. A hidden setting controls how far the pointer jumps when a detector taps it. The sign of the jump is random. Starting from zero, a single tap reveals the setting because the three possible pairs of landing points never overlap.

![The three possible walks on a seven-position dial. Starting from zero the possible outputs are one or six, two or five, and three or four.](probes/cycles.svg)

The dial represents seven nearby directions. The hidden setting is the scale of a triangle as recorded by modular arithmetic. There are eight coarse directions, each with seven finer positions and three scale settings. That gives **168 states**. This tap is an extra interaction. A fixed sequence of A, B and C moves by itself reveals no hidden scale through a direction change.

## Why study 168 states?

| Question | Result | What must be assumed |
|---|---|---|
| [How much memory does a curvature scan need?](metric/skyrecord.md) | The optimal one-lap design uses 16 directions and 168 possible records. Two laps reduce the memory to 12. | Vacuum geometry, two calibrated meridians, one repeated word through all coarse directions, a shared lookup and full base triples. |
| [Which record best separates response rates?](response/README.md) | The triple modulo 7 and direction modulo 49 win under this score. At the first scale level, three has only one scale and five gives a tie between its scales. [Changing the score](response/README.md#what-if-we-compensate-for-crowding) lets eleven beat seven. | Equal attempt rates, a branch-covariant local probe, and the worst separation over resolved angular modes and scale pairs. |
| [Which one-step probe gives the most information per mode?](probes/README.md) | The same record uniquely maximizes bits per state, up to redundant parity. This comparison includes composite moduli. | Every distinguishable state costs one unit. If storage costs bits, a 660-state competitor beats 168. |
| [Which waves have zero quadratic invariant?](dynamics/README.md) | At seven the 24 coarse modes and 144 additional null modes span precisely the mixed record. | Invisible increments act through commuting phases. The same construction works at other odd primes. |
| [Can a surface energy pick the record?](surface/README.md) | Yes under one completion. Another gives 60. Removing a topological constant gives 108 without changing the local equations. | An internal surface, metric energy and a rule comparing different topologies. |
| [Does a fixed detector keep the candidate symmetry?](symmetry/README.md) | A fixed scale-revealing direction probe cannot commute with the full fine $SU(3)$. Uniform averaging restores symmetry and erases the scale signal. | Complex amplitudes and the definition of symmetry as a unitary commuting with the specified operators. |

### A quantitative prediction and its limit

At equal attempt rates the optimized model predicts three dimensionless rates near **0.47716, 1.16667 and 1.85618** for its first angular mode. The closest spacing is about 0.68951. All primes at least 11 have a spacing bound of 0.5 in the same test. At 7 the next direction level, 343, has bound 0.34476. The proof covers arbitrary finite depths. The corresponding observable is a finite analogue of a Fourier displacement measurement, as used in [surface diffusion](https://pubs.rsc.org/en/content/articlehtml/2026/cp/d5cp04053a). These numbers apply to the specified detector. They are not measured particle properties.

For the simplest tap in the picture, the spacing is already about 0.67845. A small mixture of two tap lengths raises the worst separation to the optimum. Measuring a full jump histogram, measuring a single Fourier mode, and averaging all frequencies are three different experiments.

## What the matrices provide

<details>
<summary>Arithmetic, detector memory, shared records and communication</summary>

The [arithmetic note](arithmetic/README.md) starts with the classical Berggren matrices at the primitive triangle (3, 4, 5). It proves the earliest partial return at seven and classifies every branch-compatible refinement retaining the base triple at one odd prime. The same note gives a counterexample to unique selection by equilibrium alone.

On complex amplitudes the three moves admit a commuting group with repeated factors of sizes two and three. A fixed optimal readout splits the three equivalent fine components, reducing the dimension of the commuting algebra from 15 to 9. Treating the readout as an external measurement is physically different from making it an ever-present interaction. No argument here supplies a local gauge principle, observed matter content or gravitational dynamics.

A useful next test would be an independently specified physical system with the same branch symmetries. Its admissible noises, measured modes and costs should be fixed before looking at the preferred state count. Without that independent step, the optimization explains how to build a sensor.

### Can all 168 records return while the detector moves?

**Yes, even with the entire permutation fixed.** Use the two outer child triangles to choose [one rule for rotating the detector](metric/densehopf.md). Words in A, B and C that restore every record can approximate any rotation of the Hopf four-sphere. Under this rule, symmetry under the three moves implies symmetry under every such rotation for a continuous law. Other assignments give only a finite group.

Choose each move with probability one third, starting from the root assignment. [After 25 moves](metric/walkmix.md), even knowing the entire permutation, the average rotation matrix has Frobenius norm below 0.01 for every possible permutation. At 24 moves this fails. This measures only the average. Each individual rotation preserves all lengths and angles.

[Two arrows retain a signal](metric/arrows.md) that the mean of one arrow misses. After 25 steps conditioned on a complete return, their mean projected signed area exceeds 0.022 in a particular plane. The uniform rotation average is zero. The full second moment first comes within 0.01 of its uniform value for every permutation at step 37, in the stated norm.

**The [spinor sign](metric/spinlift.md) needs only eight directions.** Two operations that commute on triangles can differ by a minus sign on a spinor of the internal rotation space when their order is reversed. A phase controlled by direction modulo seven cancels that sign exactly. This is the smallest compatible summary of the 168 records for this task. It gives no reason to retain the finer direction modulo 49.

Here $S=A^{-1}B$ and $D=B^{-1}C$ compare the branches using inverse moves. A tilde denotes the spinor operation alone. A hat includes the record and its controlled phase.

```math
 SD=DS,\qquad \widetilde S\widetilde D=-\widetilde D\widetilde S,\qquad
 \widehat S\widehat D=\widehat D\widehat S .
```

**Which part of the record does the beam scanner actually need?** If it may forget the base triangle, the [one-lap scanner needs 56 states](metric/scanmemory.md). Those same states can correct the internal spinor signs. Two independently controlled scans then need 3,136 states. With a common control they can share 56.

### What does arithmetic tensor geometry add?

[The three-station calculation](metric/cost.md) starts with a precise task. Each station needs a shared label that lets it apply the spinor correction. It then updates its label by A, B or C. With $n$ independently movable records, the smallest such label has $8^n$ possible values. Coding the records together cannot reduce this count.

Put the stations at the corners of a unit equilateral triangle. Arithmetic tensor geometry (ATG) gives the label a cost. A construction using three pairwise wires reaches the same rate in the limit.

```math
 w_{\min}=\tfrac12\,\mathrm{perimeter}\cdot\log_2(8^n)=\tfrac92 n .
```

This is a cost for reproducing a tensor. It depends on the layout and which moves are possible. Two independently movable records need 64 labels. If they always move together, the spinor signs cancel and a single label suffices.

**Even knowing the size of every pairwise overlap can miss 42 bits.** In [two examples](metric/overlap.md#6-five-controls-identical-pair-counts), five controls act on fifteen records. Each control affects the same number in both examples, and each pair shares exactly four records. A deterministic label needs three bits in one case and 45 in the other. Which controls meet three or more at a time matters.

### Can quantum memory do better?

Suppose we encode records as pure quantum states and allow different labels to overlap. If all slots move independently, [the minimum is still eight dimensions per slot](metric/qray.md). Even without requiring a perfect readout, every minimum encoding uses mutually orthogonal states for distinct direction tuples.

[Two overlapping controls](metric/qproj.md) change that answer. Let one move slots 1 and 3 together, and the other move slots 2 and 3 together. The sign correction works with 512 distinct states in exactly **256 dimensions**. That saves one qubit. The price is that some states can no longer be perfectly distinguished in a single measurement.

**Guessing and knowing differ.** With [two preparations of the same unknown label](metric/decode.md), the best guess is right 99.78% of the time for a uniform prior. Yet no test can name a single label while ruling out every error. With three preparations an error-free test succeeds with probability $342/343$ and otherwise reports that it cannot tell.

If the auxiliary system [can move independently of the record](metric/approx.md), the same signs can be corrected in four dimensions for this example. That system has no obligation to follow the 512 labels. This distinction matters when interpreting any proposed minimum.

### Can we get the wires back?

The equilateral layout takes 4.5 units of weighted wire length per independent sign record. In large batches, converting the shared labels back to independent pairwise wires can [recover at most 4 units](metric/return.md). Try the Line preset in the [explorer](docs/index.html) to see where the gap disappears. These are costs of exact tensor conversions.

A [quantum preparation test](metric/filter.md) asks how often those algebraic maps could succeed. With independent pair sources and no messages during preparation, the probability of producing a perfect coherent label for ten independent records is at most **one in 32,768**. This restriction concerns the quantum preparation protocol.

**What changes if the stations can talk?** For one independent sign record, [three classical bits](metric/messages.md) and [six units of pair capacity](metric/price.md) suffice for a perfect coherent label every time. Both totals are necessary at unit separation. For ten such records the totals are 30 and 60. With a restricted message budget even [the weakest pair](metric/frontier.md) can set the success rate.

**Who sends the correction matters.** Suppose only the middle station shares pairs with the other two. If it cannot send a message, [even unlimited messages from the ends](metric/senders.md) leave at most a one-in-eight chance of making one perfect coherent sign label. If the middle station sends three bits, it can succeed every time with two eight-dimensional pairs.

**The same six links can give very different deadlines.** Give seven stations independent entangled pairs on their links and let messages move one link per tick. After one tick, a star can [share the eight-way superposition with certainty](metric/deadline.md). In a line the best chance of getting that state, even if an observer can choose runs later, is one in eight. The line needs three ticks for certainty. Try both layouts in the explorer under **How long do corrections take?** The test assumes a signal speed.

**A detector can keep every label and lose every fringe.** Inject an unknown eight-level input at the left end of the line. Keep one run in eight and require perfect records whenever the input is a single label. After one tick, no joint interference can survive in the accepted output registers. After two, [perfect joint interference is possible](metric/encoding.md#4-what-survives-if-every-basis-record-must-be-right) at that same rate. Try **Can perfect records lose interference?** in the explorer.

**More entanglement cannot replace every message.** On the same line, give each link one Bell pair per round and aim for one shared coherent bit per round. Over ten rounds, cap each interior station at five outgoing bits. The [best squared overlap with the ten-bit target](metric/purepairs.md) is exactly 1/32, even with more pairs. Allow five bits on average and the stations can run the full protocol half the time. This test puts no deadline on delivery.

**The same message limit can have different effects.** Give the seven-station line one tick to prepare the known eight-way state. Limit the second station to sending one bit. The best chance of perfect success on selected runs [drops from 1/8 to 1/32](metric/timepairs.md). Move the same budget to the fourth station and the chance returns to 1/8.

### Can sharing costs reveal the shape of a detector?

Imagine turning three sensors together and measuring the cost of sharing one bit. In the [calibrated spectral model](metric/flat.md), average the cost over all orientations. If it reaches half the triangle’s straight-line perimeter in calibrated units, [one triangle fixes the cost between every pair of settings](metric/costsphere.md#what-a-single-rotating-triangle-can-certify-without-pair-symmetry). The settings then bound a flat five-dimensional ball in the space of information costs. A lower reading can stay constant while individual distances change. The result describes the detector. It leaves the dynamics of spacetime open.

**What could a finite test miss?** After 100 perfectly matching three-sensor readings, a [hidden deformation](metric/sharp.md#1-an-error-that-a-finite-experiment-can-miss) can still change a distance by 0.025 in unit calibration, even if each test was chosen in response to earlier results. The [forward-move construction](metric/orbitcost.md) approximates the rotation average while returning all 168 records to their starting values. The guaranteed word lengths are very large. With freely chosen settings, a [matching upper bound](metric/mesh.md) shows that halving the worst undetected error takes roughly four times as many exact measurements in the scaling law. For [noisy measurements](metric/noisemesh.md), adding comparisons between nearby grid points gives an explicit error bound under a known calibration.

### Can a round trip measure gravity?

Send a pulse around three stations in both directions and average the elapsed times on the starting clock. Normalizing this average as a sharing cost connects it to the triangle formula above. In an assumed stationary spacetime, [dense, exact readings determine tidal forces](metric/optical.md#6-a-gravity-test-from-the-averages-alone) even after discarding which direction was faster. They can test a proposed vacuum Einstein equation. Any **finite** set of stations can give identical return times while the tidal forces at those very stations change arbitrarily. The experiment assumes free propagation and physical clocks. The arithmetic alone gives neither.

**Even empty space can hide a tide.** Suppose every clock runs at its flat-space rate and every flash arrives at the expected time from the expected direction. [Two local solutions of Einstein’s vacuum equation](metric/invisible.md) can still stretch a ring of free beads differently at the very same clock. Try **Can perfect clocks miss a tide?** in the explorer. In a static vacuum, [three initially parallel beams sent along distinct lines](metric/invisible.md#6-three-more-readings-that-can-expose-a-hidden-tide) can expose a nonzero tide by a loss of beam area, provided no beam has passed through a focus.

**What if the clock readings have errors?** Under [specified smoothness bounds](metric/finiteclock.md), 45 well-placed clocks can estimate the tidal matrix from averages. With 46, keeping the two directions separately improves how the error falls as timing precision improves. These experiments allow the spacing to change with the error bound.

In a changing vacuum, [five beams can test for curvature at their source](metric/nullsky.md). Four can miss it even over a whole flight. To recover curvature along a ray, [four specially prepared beams](metric/polarwaves.md) can provide the transverse part from the way their areas change. This requires reference axes and a calibrated affine parameter along the ray.

**What if all three sides of a triangle look flat?** In a [static vacuum construction](metric/beamtriangle.md), the clocks, travel times, beam shapes and even parallel transport agree with flat space along all three sides. One small tidal component can still change independently at each vertex. A nondegenerate tetrahedron supplies a third line at each corner and rules out that particular ambiguity.

### Where the same matrix appears in a wave equation

In [one fixed model of waves near a torus](metric/pell.md), the allowed powers and frequencies follow [the recurrence in the middle triangle move](metric/ladder.md). The third wave has frequency label 70 and leading power 98, divisible by 7 and 49 respectively. The model assumes Einstein gravity and specific couplings.

| Question | What the calculations show |
|---|---|
| Does the recurrence give 168 states? | [Eight minimal encodings](metric/words.md) visit 21 positions each. Overlap leaves **105 distinct records**. [Covering all 168 takes nine encodings](metric/orbits.md). [Uniform sampling takes twenty](metric/uniform.md). |
| Can a falling observer tell the waves apart? | [One exact tidal history](metric/phase.md) recovers the wave up to reflection. With two measured components, [one sample per mode](metric/tidal.md) suffices for a fixed finite list of the first modes. |
| Which geometry makes the signal easiest to read? | In the [short-fall comparison](metric/select.md) on a fixed square at a fixed coupling, the middle recurrence wins with at least two unknown modes. [Varying the coupling](metric/coupling.md), [the cover](metric/degree.md) or [the launch advantage](metric/fleet.md) can reverse the ranking. |
| What if seven observers share only the average? | Two thirds of modes disappear from the linear response. [The nonlinear average](metric/ring.md) recovers the wave up to a cyclic shift. The answer is [very sensitive to readout errors](metric/mean_noise.md). |
| Can the wave tell time? | The [shape of a two-component record](metric/selftime.md) usually reveals the missing timestamps. [Two launches a seventh of a turn apart](metric/pair.md) optimally guard against a straight-line ambiguity for the first two modes. They can miss the third. |

### Same number of readings, very different precision

Suppose only the first two wave modes can be present. Each station reports two tidal components and we keep just their average. For short observation times, **four fixed snapshots are necessary and sufficient on both rings**. The precision needed to recover a weak signal changes dramatically.

| Stations | Modes lost at linear order | First two modes, optimal count | Precision factor to halve the error scale |
|---|---|---|---|
| [7](metric/ring.md) | 2 out of 3 | [4 fixed](metric/few.md) or [3 adaptive](metric/binary.md) | [128](metric/mean_noise.md) |
| [49](metric/orbit49.md) | 20 out of 21 | [4 fixed](metric/four49.md) or [3 adaptive](metric/menu49.md) | [About 563 trillion](metric/noise49.md) |

The last column follows from the worst-case powers of bounded error on the final mean, at fixed short duration below saturation. These are scaling laws. Exact mean histories on both rings recover the whole smooth wave up to a common station shift, even with infinitely many modes.

At [seven](metric/binary.md) and [49 stations](metric/menu49.md), one timing decision saves a reading even with bounded noise. Both designs retain the worst-case error rate of continuous observation. Read at one quarter and one half of the interval, then choose between three quarters and the end.

</details>

## What if the detector moves too?

<details>
<summary>Measurements, joint symmetry and hidden information</summary>

In a [classical ring instrument](metric/device.md), each station can compare its reading with a moving ripple in the detector. Shifting both rings leaves the result unchanged. A prepared reference can turn a seventh-root dependence on readout noise into a linear one. Motion alone does not guarantee that gain.

**A joint measurement can respect the full symmetry and keep information in correlations.** The distinction is familiar from a double slit. When the paths leave distinguishable records, the interference disappears from the unsorted counts even if the detector is never read. The phase can survive in the combined state. In the ABC model a second issue arises because the symmetry itself can rotate one scale into another. With a completely symmetric detector and readout there is no absolute scale signal.

| Experiment | Result | What has to be supplied |
|---|---|---|
| [Two scales as two paths](paths/README.md) | Exact visibility and distinguishability. Under full joint symmetry an unchanged pair of scale inputs cannot leave different tags. | Coherent amplitudes, the same initial detector for both inputs, and a recombiner. |
| [A finite quantum reference](reference/README.md) | A 20-level apparatus implements the coherent signed hop on 1 in 9 trials. Both output ports preserve the quantum state jointly. A separate direct comparison identifies the scale on 1 in 8 trials with zero errors. | A prepared orientation and a coupling. Inconclusive results are essential for exact invariant discrimination. |
| [Moving frames](gauge/README.md) | Comparing complete frames alone gives trivial closed loops. Projecting onto moving subspaces can give rotations whose order matters. | A physical rule for transport. |
| [A joint space with two coarse and three fine states](joint/README.md) | Closed cycles generate the group below. An explicit curvature constraint rules out general independent gauge fields. | A dual detector, a symmetry-preserving sector, freely variable settings with nonzero first-order mixing, and frequent two-outcome measurements. |
| [A detector that remembers the order of two changes](joint/interferometer.md) | The two paths can become perfectly distinguishable even with a finite number of steps. In the ideal limit neither half of the detector pair alone can tell them apart. | A programmed sequence, a conjugate reference and coherent record keeping. |
| [An orientation with quantum kinetic energy](joint/rotor.md) | A three-level system can line up with the reference every time. A passive classical reference driving unitary rotations gives one hit in three. A sharp speed limit bounds the difference at short times. | A kinetic gap, an entangled pair and controlled interactions with just one member. |
| [Losing part of the detector](joint/storage.md) | One pulse transfers the original entanglement to the rotor. A [two-probability test](joint/storage.md#3-where-does-the-original-entanglement-go) can detect the new entanglement. The rotor alone preserves an eight-dimensional code, or all nine dimensions with either member of the pair. | Access to the reference as a quantum memory and calibrated joint measurements. |

The paired rotations produced by the moving two-band measurement form

```math
S(U(2)\times U(3))\simeq
\big(SU(2)\times SU(3)\times U(1)\big)/\mathbb Z_6 .
```

This is [one possible global form of the Standard Model gauge group](https://arxiv.org/abs/1705.01853). The group here describes what happens after a closed cycle of **detector settings**. The [field test](joint/README.md#4-a-field-configuration-the-detector-cannot-generate) shows exactly where that correspondence stops. No measured force or particle spectrum has been derived.

</details>

## Can a changing geometry lift the curvature restriction?

The answer depends on what moves. An [independent internal connection](ambient/README.md) can break the original curvature identity, while a change of spacetime metric alone leaves it intact. A moving detector can reproduce some [exact gauge waves](geometry/beam.md). Other fields agree with the detector at launch and then [accelerate differently](geometry/propagation.md). Matching a symmetry group or a snapshot leaves the dynamics open.

See [the geometry guide](RESULTS.md#can-a-changing-geometry-lift-the-curvature-restriction) for the field equations, component counts and counterexamples.

## Does gravity emerge?

Information preservation alone has not selected a spacetime law. A [conditional wave test](metric/waverigidity.md) singles out a gravitational action in a restricted class. Several [other models](metric/nut.md) begin with the Einstein equations as input.

<details>
<summary>Spacetime assumptions, candidate field equations, clocks and horizons</summary>

**Some experiments assume Einstein’s equations.** In one family, two [model universes](metric/nut.md) share the full detector record, starting spatial geometry and total expansion rate. They stretch differently in individual directions. A falling observer with a way to measure curvature can tell them apart.

**Could every Einstein solution fit a different law too?** [Yes, in a specified class of actions](metric/dynamics_test.md). An extra term can allow a scalar wave that changes clock rates while the detector fields and light paths agree. Another term can [hide from perturbation tests to every order](metric/branch.md). If we require a nontrivial metric equation that stays second order for arbitrary fields, the classification leaves only the original dynamics up to normalization and terms with no local effect. This test assumes all Einstein solutions as input.

The result extends to [laws that use the entire Ricci tensor](metric/riccilaw.md). The test uses the detector's actual equations to constrain which changes in its motion are possible. It allows infinitely many candidate laws if higher derivatives are admitted.

**Does the wave make a physical difference in the model?** Release two clocks where the same sinusoid crosses zero in opposite directions. [One clock has infinite future proper time. The other encounters unbounded tidal forces in finite time.](metric/escape.md#3-the-observer-launched-from-the-central-torus) All scalar polynomial curvature invariants can agree throughout. This assumes the full continuation of the wave, which also permits closed timelike curves on the angularly periodic quotient.

**There is a serious limit on prediction.** [Unwrapping the angles](metric/causal.md) removes closed paths through time, yet different events can still have exactly the same past and future. Even inside a smaller region with a good time coordinate, [no globally hyperbolic region can contain the whole singular fall](metric/diamond.md) at a common zero with all slopes negative. This qualification matters whenever we use measurements arbitrarily close to that endpoint.

For the lowest pure wave, [the limiting cutoff is about 14.63%](metric/diameter.md). Start late enough and a clock segment leaving 15% of the remaining time can fit inside a globally hyperbolic region. A segment leaving 14% cannot. The same ratio governs how quickly the gaps between focusing events shrink.

A wave at label 17 and a mixture of labels 3 and 99 can give the same leading divergence in the tidal trace. With negative slopes at a common zero, [one more tidal component](metric/stretch.md) distinguishes every pure wave from every mixture in this class. Both readings are ideal limits.

**Can the other modes cancel the danger?** If all waves share a zero, [the clock launched there has a finite past or future](metric/barrier.md) in every nonzero global Pell wave, even with infinitely many modes. Arbitrarily many derivatives at launch can agree while future lifetimes differ. Near a finite mixture with all slopes negative, [adjusting one launch angle](metric/stability.md) keeps the singular fall even when the shared zero disappears.

On the tuned fall, [a tiny cloud repeatedly focuses in one direction](metric/focus.md). The time gaps shrink geometrically. For the lowest pure wave, each late gap is about 14.63% of the previous one. A [timing rule](metric/focus.md#choosing-the-window-from-readings-with-timing-error) relates those gaps to the measured rotation without knowing when the fall ends. It assumes infinitesimal separations and correctly identified events.

Allowing slopes of both signs changes what the clock can identify. [A pure wave and a mixture](metric/impostor.md) can give the same lifetime, tidal limits and focusing ratios. Even the geometry at launch and on the limiting orbit can agree to any chosen finite order.

[Every nonzero wave in the fixed model without constant curl](metric/degenerate.md) admits a singular fall, even with arbitrary phases and infinitely many modes. This result allows the observer to start away from the torus. For a pure wave the [clock lifetime](metric/lifetime.md) also measures amplitude in the weak and strong regimes.

[A finite number of exact tidal readings](metric/contact.md) can still distinguish the waves up to reflection given a mode count bound and suitable bounds on the observing window. The clock need not know when the fall ends. The proof gives no practical count or noise tolerance.

**What gives the imitation away?** [A small oscillation](metric/subleading.md) distinguishes the matched waves. A clock can time how long the tide takes to pass between two specified levels. [Varying the wave strength](metric/lifetail.md) can reveal the spacing from the middle matrix in the leading lifetime change for one choice of amplitudes. Other choices can hide infinitely many modes.

At a shared zero with all slopes negative, [one limiting tidal number at each wave strength](metric/curve.md) recovers the wave shape. A lifetime calibration fixes the scale. This assumes access to repeated experiments with precisely controlled strengths.

Suppose there are at most two unknown modes. [Three fixed strengths always suffice](metric/curvecount.md) for the wave shape. [Choosing the second strength after the first result](metric/curvemenu.md) cuts that to two. Each run still requires a limiting measurement. [A second tidal component](metric/curvepair.md) can reveal how the first reading changes with strength.

**How much freedom is left in the law of gravity?** Allow a candidate law to use [all twenty curvature components](metric/riemannlaw.md). If it accepts every original solution and its metric equation never needs fourth derivatives of the metric, only the original local dynamics survive in this class, apart from the case of no dynamics. Testing only which small disturbances are possible can miss [even a quadratic change](metric/riccimodes.md) in the action. Both results assume the original Einstein model as the test.

**Can the symmetry of the detector make a hidden change visible?** Yes, in the [Hopf four-sphere model](metric/blocks.md). Assume its full rotation symmetry and analytic dependence on the Ricci tensor and detector data. Every genuine quadratic change in the Einstein residual then permits an extra linear disturbance on some original background. Cubic changes can still escape this test.

A [single prescribed sequence](metric/family.md) of model universes works for every law in this rotation test. [Any finite subgroup](metric/finitehopf.md) alone still permits hidden quadratic corrections. A different test asks for [exactly the same local solutions](metric/exactlaw.md), even far from the original ones. That excludes modifications of arbitrarily high order in two analytic classes. It assumes complete knowledge of which histories are possible.

### Can a clock catch its own flash of light?

In the specified wave, [one ray returns](metric/fold.md) just before a cloud of freely falling particles first focuses. A combination of the frequency change, angle and clock readings tends to $3/4$. [Three consecutive returns](metric/flash.md#4-three-consecutive-returns) give another test approaching $5/4$ without the cloud.

**Which measurements can tell two worlds apart?** A [different spacetime](metric/fit.md) can copy five readings exactly on every leg of arbitrarily long finite experiments. Its observer lives forever. The light travels entirely through vacuum. The experiments happen at [increasingly late times](metric/echocontrol.md#5-what-the-clock-can-still-establish).

Now keep track of which way the light leaves and returns using the same frame for two flashes. [Those four directions and the two frequency changes](metric/axis.md) rule out every imitation with a common parallel lightlike vector, including the one we constructed. Other geometries remain possible.

For flash $i$, let $`o_i`$ and $`h_i`$ be the outgoing and received propagation directions, and let $`F_i`$ be the frequency gain. Define two rows $`D_i`$ and their matrix of dot products $M$.

```math
 D_i=o_i-F_i h_i,\qquad b_i=1-F_i,\qquad M_{ij}=D_i\cdot D_j.
```

When the rows are independent, a common parallel lightlike vector requires $`b^{\mathsf T}M^{-1}b\le 1`$. The falling clock gives a value **above one** for sufficiently late returns. The excess shrinks as the clock falls, making the ideal test increasingly sensitive to errors.

### What could a falling clock learn?

In the [clock experiment](metric/crossings.md) the observer measures three numbers describing spacetime curvature. The graph follows two different models at the same curvature levels. Each white circle marks a time when all three numbers match. The orange point marks a place where one extra reading would expose the difference.

[![Difference between two falling clocks with six verified zero crossings](metric/crossings.svg)](metric/crossings.md)

| How are the alarms chosen? | Minimum for the stated guarantee |
|---|---|
| [Fixed times](metric/seven.md), or [continuous adjustment](metric/schedule.md) based on earlier readings | **Seven** for universal recovery. Six alarms can miss a twist. |
| [Random times](metric/schedule.md#2-five-randomized-times-suffice-for-each-fixed-model) | **Five** with probability one for each model chosen before the draw. |
| [Choices that can jump](metric/choices.md) as earlier readings change | **Five** for every model. A [finite menu](metric/menu.md) suffices on any specified compact regular parameter class. |

These counts include the initial observation. They concern the unperturbed expanding family and the given curvature measurements. Seven preset times require only ten scalar values in total. The count comes from the measurement equations. The [polynomial control experiment](metric/design.md) shows how seven can also arise in measurement problems with no prime input. We found no evidence linking the clock threshold to the arithmetic prime.

Even continuous monitoring has a [precision limit](metric/window.md) under bounded errors. Halving an already short observation window can require about 64 times finer precision for the same worst-case accuracy in the normalized mass.

### Which symmetries follow from the equations?

In a [global orthogonal chart](metric/one.md), a single torus on which the metric coefficients are independent of the angles forces that symmetry throughout the connected region. A [boost around a cycle](metric/boost.md) can hide tidal waves when the chart only works locally. With equal setting strains, [angular twists allowed by the linear approximation](metric/harmonic.md) can fail the second-order equations.

On the [expanding branch with three periodic spatial coordinates](metric/periodic.md), second-order consistency excludes angular variation at first order even if the perturbation grows without bound toward the simple horizon. This requires the equations all the way up to that open end, or an additional regularity condition.

The [full guide](RESULTS.md#does-gravity-emerge) covers these assumptions, [wave measurements](metric/both.md), [hidden information in spin comparisons](metric/spins.md) and the limits of reconstructing gravity from the detector.

</details>

## Reproduce

Run `sh arithmetic/tables/verify.sh` for the [Lean proofs](arithmetic/tables/README.md#replay). The main Python checks below include the ABC enumeration, small prime powers and Gregorian dates. The C++ timings are separate.

The [rank-26 preprint and worked example](paper/Bianchi-I-rank-26.md#reproduction-and-citation) have a separate Python 3.12 environment and verification commands.

For the main collection, use Python 3.9 or later with the standard library. Run from the repository root without optimization.

```sh
python3 verify.py
```

Each `MATCH` means the program reproduced its saved output or diagram. Read [the evidence guide](RESULTS.md#how-to-read-the-evidence) for the distinction between numerical samples, exact finite statements and general proofs.

The runner checks for common GitHub math rendering errors. It then executes each study, compares its output with the committed results and checks both diagrams against their generators. Exact checks cover the finite actions, partitions, commutants, comparison measurement, curvature ranks and trace identity. Numerical checks include response rates, actuator amplitudes and products of moving projectors. No network, account or external data are needed.

For the rotation experiments the Python tests check bounds using the saved integer tables. The [first moment](metric/walkmix.md) and [second moment](metric/arrows.md) notes include C++17 commands to regenerate the tables independently.

For an independent worksheet in Maxima, start in the repository root and run

```maxima
batchload("arithmetic/ABC_Seven.mac")$
```

This worksheet covers the initial returns, the two frames, and the three record sizes. The Python checks cover the additional physical models.

## Typeset the summary

The PDF and its editable source are in [paper](paper/ABC-168.tex). To compile with Tectonic, run the following from the repository root. This is optional and separate from the numerical checks.

```sh
tectonic paper/ABC-168.tex
tectonic paper/Bianchi-I.tex
tectonic paper/Bianchi-I-rank-26.tex
```

## Background

- [Quadratic forms and their Berggren trees](https://www.sciencedirect.com/science/article/pii/S0022314X1730344X) gives the original matrix convention.
- [Zywina, Example 1.5](https://pi.math.cornell.edu/~zywina/papers/AtkinLehner/AtkinLehner.pdf#page=5) studies the related level 49 and 7 modular curve. Its 168 automorphisms and this 168-element record are distinct actions.
- [Nevins on branching rules](https://doi.org/10.4153/CJM-2005-026-1) provides context for the repeated representation layers.
- [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) supplies the sharing cost and the asymptotic wire bound in [the three-station problem](metric/cost.md). The earlier sensor optimization criteria are separate assumptions.
