import Std

/-!
# Exact finite readings of the ABC triangle tree

Lean 4.37.0 with Std. Run from this directory with
`lean +leanprover/lean4:v4.37.0 PrimeABC.lean`.

Read `Visit`, `Compatible`, `Reads`, `Count`, then `completeABC` and `only49`.
The three integer matrices act on residue triples from the seed (3,4,5).
A label may group visited triples. Equal labels must imply equal base
triples modulo p and remain equal under each branch. No conditions are
placed on labels of unvisited triples.

For every odd prime power the compatible labels are precisely the
triple and projective-direction resolutions (s+1,d+1), 0 ≤ s ≤ d ≤ k.
`reachableTriples` checks the seed and orbit, `iffABC` the classification,
`allDepths` existence, `orderABC` the exact refinement order, `countABC`
the number of labels. `counts49` and `only49` specialize to p=7, k=1.
No criterion choosing one of the admissible resolutions is assumed.

The auxiliary proof first treats odd-modulus pairs and A/B actions.
`extendedStep` and `extendedRetains` justify using that result on labels
of visited triples, assigning unreachable pairs a fresh label.
-/
namespace ABC168
open Fin.NatCast
open Lean.Grind

variable {n : Nat} [NeZero n] {Y : Type}

structure Stable (f : Fin n → Fin n → Y) : Prop where
  odd : n % 2 = 1
  A : ∀ {x y u v}, f x y = f u v → f x (2*x+y) = f u (2*u+v)
  B : ∀ {x y u v}, f x y = f u v → f y (x+2*y) = f v (u+2*v)

variable {f : Fin n → Fin n → Y}

theorem twiceInverse (odd : n % 2 = 1) : ∃ t : Fin n, t*2 = 1 := by
  have hn : (↑n : Fin n) = 0 := by
    apply Fin.ext; rw [Fin.val_natCast]; exact Nat.mod_self _
  have h : n = 2*(n/2)+1 := by omega
  refine ⟨(↑(n/2) : Fin n)+1, ?_⟩
  have hs : (↑(2*(n/2)+1) : Fin n) = 0 := (congrArg Nat.cast h.symm).trans hn
  grind

theorem castVal (x : Fin n) : (↑x.val : Fin n) = x := by
  apply Fin.ext; rw [Fin.val_natCast]; exact Nat.mod_eq_of_lt x.isLt

variable {x y u v : Fin n}

theorem Stable.iterA (r : Stable f) (h : f x y = f u v) (k : Nat) :
    f x (↑k*2*x+y) = f u (↑k*2*u+v) := by
  induction k with
  | zero => grind
  | succ k ih =>
    have h' := r.A ih
    grind

theorem Stable.lower (r : Stable f) (t : Fin n) (h : f x y = f u v) :
    f x (t*x+y) = f u (t*u+v) := by
  obtain ⟨d,hd⟩ := twiceInverse r.odd
  have h' := r.iterA h (t*d).val
  rw [castVal] at h'
  grind

theorem Stable.swap (r : Stable f) (h : f x y = f u v) :
    f y x = f v u := by
  have h' := r.lower (-2) (r.B h)
  grind

theorem Stable.upper (r : Stable f) (t : Fin n) (h : f x y = f u v) :
    f (t*y+x) y = f (t*v+u) v := r.swap (r.lower t (r.swap h))

theorem Stable.flip (r : Stable f) (h : f x y = f u v) :
    f x (-y) = f u (-v) := by
  have h' := r.swap (r.upper (-1) (r.lower 1 (r.upper (-1) h)))
  have first (a b : Fin n) : 1*(-1*b+a)+b = a := by grind
  have second (a b : Fin n) : (-1)*a+(-1*b+a) = -b := by grind
  rw [first, first, second, second] at h'
  exact h'

theorem Stable.scale (r : Stable f) {a b : Fin n} (hab : a*b = 1)
    (h : f x y = f u v) : f (a*x) (b*y) = f (a*u) (b*v) := by
  have h' := r.upper a (r.lower (-b) (r.upper a (r.swap (r.flip h))))
  grind

/-- The lower shears and diagonal units that keep the record at (1,0). -/
def Lower (f : Fin n → Fin n → Y) (t : Fin n) := f 1 t = f 1 0
def Diag (f : Fin n → Fin n → Y) (a : Fin n) := f a 0 = f 1 0

theorem Stable.addLower (r : Stable f) {s t : Fin n} (hs : Lower f s) (ht : Lower f t) :
    Lower f (s+t) := by
  unfold Lower at *
  have hc := r.lower s ht
  grind

theorem Stable.mulLower (r : Stable f) {t : Fin n} (ht : Lower f t) (s : Fin n) :
    Lower f (s*t) := by
  have aux (k : Nat) : Lower f ((↑k : Fin n)*t) := by
    induction k with
    | zero =>
      rw [show (↑(0 : Nat) : Fin n)*t = 0 by grind]
      exact rfl
    | succ k ih =>
      rw [show (↑(k+1) : Fin n)*t = ↑k*t + t by grind]
      exact r.addLower ih ht
  simpa only [castVal] using aux s.val

/-- Once a is invertible, compatibility splits the root class into the
    conditions on the diagonal entry and the raw lower entry. -/
theorem Stable.split (r : Stable f) {a b c : Fin n} (hab : a*b=1) :
    f a c = f 1 0 ↔ Diag f a ∧ Lower f c := by
  constructor
  · intro h
    have neg : f a (-c) = f 1 0 := by
      have hh := r.flip h
      grind
    have double : Lower f (2*(c*b)) := by
      have h' := r.lower (2*(c*b)) neg
      rw [show 2*(c*b)*a+ -c = c by grind,
          show 2*(c*b)*1+0 = 2*(c*b) by grind] at h'
      exact h'.symm.trans h
    obtain ⟨q,hq⟩ := twiceInverse r.odd
    have hc : Lower f c := by
      have h' := r.mulLower double (q*a)
      rw [show q*a*(2*(c*b)) = c by grind] at h'
      exact h'
    have h0 := r.lower (-(b*c)) h
    rw [show -(b*c)*a+c = 0 by grind,
        show -(b*c)*1+0 = (-b)*c by grind] at h0
    exact ⟨h0.trans (r.mulLower hc (-b)), hc⟩
  · rintro ⟨hd,hc⟩
    have h1 := r.lower (b*c) hd
    rw [show b*c*a+0 = c by grind,
        show b*c*1+0 = b*c by grind] at h1
    exact h1.trans (r.mulLower hc b)

theorem Stable.mulDiag (r : Stable f) {a b c : Fin n} (hab : a*b = 1)
    (ha : Diag f a) (hc : Diag f c) : Diag f (a*c) := by
  unfold Diag at *
  have hh := r.scale hab hc
  grind

theorem Stable.invDiag (r : Stable f) {a b : Fin n} (hab : a*b = 1)
    (ha : Diag f a) : Diag f b := by
  unfold Diag at *
  have hh := r.scale (show b*a=1 by grind) ha
  grind

/-- The upper shear forces the diagonal subgroup to contain every
    principal unit coming from an allowed lower step. -/
theorem Stable.diagOfLower (r : Stable f) {t b : Fin n} (h : Lower f t)
    (hb : (1+t)*b = 1) : Diag f (1+t) := by
  have e : f (1+t) t = f 1 0 := by
    have h' := r.upper 1 h
    grind
  exact ((r.split hb).mp e).1

private theorem leastMember {P : Nat → Prop} {N : Nat} (h : P N) :
    ∃ d, P d ∧ ∀ j, P j → d ≤ j := by
  induction N using Nat.strongRecOn with
  | ind k ih =>
    by_cases hx : ∃ j, j < k ∧ P j
    · obtain ⟨j,hj,hm⟩ := hx
      exact ih j hj hm
    · exact ⟨k,h,fun j hj => Nat.le_of_not_lt (fun hlt => hx ⟨j,hlt,hj⟩)⟩

/-- A positive period subgroup of the naturals consists exactly of the
    multiples of one divisor. Used separately for addition and for powers. -/
theorem periodDivisor (P : Nat → Prop) {N : Nat} (hn : 0 < N) (period : P N)
    (zero : P 0) (step : ∀ a b, P b → (P (a+b) ↔ P a)) :
    ∃ d : Nat, 0 < d ∧ d ∣ N ∧ ∀ m, P m ↔ d ∣ m := by
  obtain ⟨d,⟨hd,hpd⟩,hmin⟩ := leastMember (P := fun j => 0 < j ∧ P j) ⟨hn,period⟩
  have mult (k : Nat) : P (d*k) := by
    induction k with
    | zero => simpa using zero
    | succ k ih =>
      rw [Nat.mul_succ]
      exact (step _ d hpd).mpr ih
  have charac (m : Nat) : P m ↔ d ∣ m := by
    constructor
    · intro hm
      have rem := (step (m%d) (d*(m/d)) (mult (m/d))).mp
      rw [Nat.mod_add_div] at rem
      apply Nat.dvd_of_mod_eq_zero
      by_cases hz : 0 < m%d
      · exact False.elim (Nat.not_le.mpr (Nat.mod_lt m hd) (hmin _ ⟨hz,rem hm⟩))
      · omega
    · rintro ⟨k,rfl⟩
      exact mult k
  exact ⟨d,hd,(charac N).mp period,charac⟩

theorem Stable.lowerDivisor (r : Stable f) :
    ∃ d : Nat, 0 < d ∧ d ∣ n ∧ ∀ t : Fin n, Lower f t ↔ d ∣ t.val := by
  let P : Nat → Prop := fun j => Lower f (↑j : Fin n)
  have period : P n := by
    have hn : (↑n : Fin n) = 0 := by
      apply Fin.ext; rw [Fin.val_natCast]; exact Nat.mod_self _
    unfold P
    rw [hn]
    exact rfl
  have step (a b : Nat) (hb : P b) : P (a+b) ↔ P a := by
    unfold P at *
    rw [Semiring.natCast_add]
    constructor
    · intro h
      have hn := r.addLower h (r.mulLower hb (-1))
      rw [show (↑a : Fin n)+↑b+ -1*↑b = ↑a by grind] at hn
      exact hn
    · intro ha
      exact r.addLower ha hb
  obtain ⟨d,hd,divides,charac⟩ := periodDivisor P (Nat.pos_of_ne_zero (NeZero.ne n))
    period (by unfold P; rw [show (↑(0 : Nat) : Fin n) = 0 by grind]; exact rfl) step
  refine ⟨d,hd,divides,fun t => ?_⟩
  simpa only [P,castVal] using charac t.val

/-- Primality is stated by Euclid's lemma to stay within the standard library. -/
structure Prime (p : Nat) : Prop where
  gt : 1 < p
  prod : ∀ a b : Nat, p ∣ a*b → p ∣ a ∨ p ∣ b

variable {p k : Nat}

theorem Prime.divPow (pr : Prime p) {d : Nat} (h : d ∣ p^k) :
    ∃ j, j ≤ k ∧ d = p^j := by
  have hp : 0 < p := Nat.lt_trans Nat.zero_lt_one pr.gt
  induction k generalizing d with
  | zero =>
    rw [Nat.pow_zero] at h
    exact ⟨0,Nat.le_refl 0, Nat.eq_one_of_dvd_one h⟩
  | succ k ih =>
    obtain ⟨e,he⟩ := h
    rw [Nat.pow_succ, Nat.mul_comm] at he
    have hd : p ∣ d*e := by rw [←he]; exact Nat.dvd_mul_right _ _
    rcases pr.prod d e hd with hd | hd
    · obtain ⟨m,rfl⟩ := hd
      rw [Nat.mul_assoc] at he
      obtain ⟨j,hj,rfl⟩ := ih (d:=m) ⟨e,Nat.mul_left_cancel hp he⟩
      exact ⟨j+1,by omega,by rw [Nat.pow_succ, Nat.mul_comm]⟩
    · obtain ⟨m,rfl⟩ := hd
      rw [←Nat.mul_assoc, Nat.mul_comm d p, Nat.mul_assoc] at he
      obtain ⟨j,hj,hp'⟩ := ih (d:=d) ⟨m,Nat.mul_left_cancel hp he⟩
      exact ⟨j,by omega,hp'⟩

theorem dvdCast {d m : Nat} (h : d ∣ n) :
    d ∣ (m : Fin n).val ↔ d ∣ m := by
  rw [Fin.val_natCast, Nat.dvd_iff_mod_eq_zero, Nat.mod_mod_of_dvd _ h,
      Nat.dvd_iff_mod_eq_zero]

def principal (p s : Nat) (a : Fin n) : Prop := p^s ∣ (a-1).val

/-- Arithmetic interface. For odd prime p and n=p^(k+1), the intended
    g is 1+p. No property of f occurs in these arithmetic inputs. -/
structure Tower (n p k : Nat) [NeZero n] (g : Fin n) : Prop where
  prime : Prime p
  modulus : n = p^(k+1)
  cyclic : ∀ a, principal p 1 a → ∃ j : Nat, a = g^j
  levels : ∀ (j s : Nat), s ≤ k → (principal p (s+1) (g^j) ↔ p^s ∣ j)

variable {g : Fin n}

theorem Tower.period (T : Tower n p k g) : g^(p^k) = 1 := by
  have h := (T.levels (p^k) k (Nat.le_refl k)).mpr (Nat.dvd_refl _)
  unfold principal at h
  rw [← T.modulus] at h
  have z : g^(p^k) - 1 = 0 := by
    apply Fin.ext
    rw [Fin.val_zero]
    exact Nat.eq_zero_of_dvd_of_lt h (Fin.isLt _)
  grind

theorem Tower.powInv (T : Tower n p k g) (j : Nat) : ∃ b : Fin n, g^j*b = 1 := by
  have h := T.period
  have hp : 0 < p := Nat.lt_trans Nat.zero_lt_one T.prime.gt
  have hp' : 0 < p^k := Nat.pow_pos hp
  have inv : g * g^(p^k-1) = 1 := by
    rw [CommSemiring.mul_comm, ← Semiring.pow_succ]
    rw [show p^k-1+1=p^k by omega]
    exact h
  induction j with
  | zero => exact ⟨1,by rw [Semiring.pow_zero];grind⟩
  | succ j ih =>
    obtain ⟨b,hb⟩ := ih
    exact ⟨b*g^(p^k-1),by rw [Semiring.pow_succ]; grind⟩

theorem Stable.diagDivisor (r : Stable f) (T : Tower n p k g) :
    ∃ s, s ≤ k ∧ ∀ a : Fin n, principal p 1 a →
      (Diag f a ↔ principal p (s+1) a) := by
  let P : Nat → Prop := fun j => Diag f (g^j)
  have step (a b : Nat) (hb : P b) : P (a+b) ↔ P a := by
    obtain ⟨z,hz⟩ := T.powInv b
    unfold P at *
    rw [Semiring.pow_add, CommSemiring.mul_comm]
    constructor
    · intro h
      have h' := r.mulDiag (show z*g^b=1 by grind) (r.invDiag hz hb) h
      rw [show z*(g^b*g^a) = g^a by grind] at h'
      exact h'
    · intro ha
      exact r.mulDiag hz hb ha
  have hp := Nat.lt_trans Nat.zero_lt_one T.prime.gt
  obtain ⟨d,_,divides,charac⟩ := periodDivisor P (Nat.pow_pos (n:=k) hp)
    (by unfold P;rw [T.period];exact rfl)
    (by unfold P;rw [Semiring.pow_zero];exact rfl) step
  obtain ⟨s,hs,rfl⟩ := T.prime.divPow divides
  refine ⟨s,hs,fun a ha => ?_⟩
  obtain ⟨j,rfl⟩ := T.cyclic a ha
  exact (charac j).trans (T.levels j s hs).symm

def signed (p s : Nat) (a : Fin n) := principal p s a ∨ principal p s (-a)

/-- Coarse retention at the root and invariance under simultaneous sign
    are the two hypotheses on how labels are read out. -/
structure Retains (f : Fin n → Fin n → Y) (p : Nat) : Prop where
  sign : ∀ a c, f (-a) (-c) = f a c
  coarse : ∀ a c, f a c = f 1 0 → signed p 1 a ∧ p ∣ c.val

theorem principal.down {a : Fin n} {s : Nat}
    (ha : principal p (s+1) a) : principal p 1 a :=
  Nat.dvd_trans (Nat.pow_dvd_pow p (by omega : 1 ≤ s+1)) ha

theorem Tower.invSigned (T : Tower n p k g) {a : Fin n}
    (ha : signed p 1 a) : ∃ b : Fin n, a*b = 1 := by
  rcases ha with h | h
  · obtain ⟨j,rfl⟩ := T.cyclic a h
    exact T.powInv j
  · obtain ⟨j,hj⟩ := T.cyclic (-a) h
    obtain ⟨b,hb⟩ := T.powInv j
    rw [←hj] at hb
    exact ⟨-b, by grind⟩

theorem Stable.lowerDepth (r : Stable f) (T : Tower n p k g) (B : Retains f p) :
    ∃ d, 1 ≤ d ∧ d ≤ k+1 ∧ ∀ t : Fin n, Lower f t ↔ p^d ∣ t.val := by
  obtain ⟨a,_,ha,h⟩ := r.lowerDivisor
  have had := ha
  rw [T.modulus] at had
  obtain ⟨d,hd,rfl⟩ := T.prime.divPow had
  refine ⟨d,?_,hd,h⟩
  have hl := (h (p^d : Nat)).mpr ((dvdCast ha).mpr (Nat.dvd_refl _))
  have hp := (B.coarse _ _ hl).2
  have hpn : p ∣ n := by rw [T.modulus,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  have hm := (dvdCast hpn).mp hp
  by_cases h0 : d = 0
  · rw [h0,Nat.pow_zero] at hm
    exact False.elim ((Nat.ne_of_gt T.prime.gt) (Nat.eq_one_of_dvd_one hm))
  · omega

/-- The class of the root (1,0) is a signed scale congruence and a
    direction congruence. Both depths and their order are conclusions. -/
theorem rootClass (r : Stable f) (T : Tower n p k g) (B : Retains f p) :
    ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧
      ∀ a c : Fin n, f a c = f 1 0 ↔ signed p s a ∧ p^d ∣ c.val := by
  obtain ⟨d,hd,hk,lowerChar⟩ := r.lowerDepth T B
  obtain ⟨s,hs,diagChar⟩ := r.diagDivisor T
  have signD (a : Fin n) : Diag f (-a) ↔ Diag f a := by
    have h := B.sign a 0
    unfold Diag
    rw [show -(0:Fin n) = 0 by grind] at h
    rw [h]
  have order : s+1 ≤ d := by
    have dr : p^d ∣ n := by rw [T.modulus];exact Nat.pow_dvd_pow p hk
    have ds : p^(s+1) ∣ n := by rw [T.modulus];exact Nat.pow_dvd_pow p (by omega)
    let t : Fin n := ↑(p^d)
    have ht : p^d ∣ t.val := (dvdCast dr).mpr (Nat.dvd_refl _)
    have h1 : principal p 1 (1+t) := by
      unfold principal
      rw [show (1:Fin n)+t-1=t by grind]
      exact Nat.dvd_trans (Nat.pow_dvd_pow p hd) ht
    obtain ⟨b,hb⟩ := T.invSigned (a:=1+t) (.inl h1)
    have h2 := (diagChar _ h1).mp (r.diagOfLower ((lowerChar _).mpr ht) hb)
    unfold principal at h2
    rw [show (1:Fin n)+t-1=t by grind] at h2
    have le := Nat.le_of_dvd (Nat.pow_pos (Nat.lt_trans Nat.zero_lt_one T.prime.gt))
      ((dvdCast ds).mp h2)
    exact (Nat.pow_le_pow_iff_right T.prime.gt).mp le
  refine ⟨s+1,d,by omega,order,hk,fun a c => ?_⟩
  constructor
  · intro h
    have h1 := (B.coarse a c h).1
    obtain ⟨b,hb⟩ := T.invSigned h1
    obtain ⟨da,lc⟩ := (r.split hb).mp h
    refine ⟨?_, (lowerChar _).mp lc⟩
    rcases h1 with h1 | h1
    · exact .inl ((diagChar _ h1).mp da)
    · exact .inr ((diagChar _ h1).mp ((signD a).mpr da))
  · rintro ⟨ha,hc⟩
    have h1 : signed p 1 a := Or.imp principal.down principal.down ha
    obtain ⟨b,hb⟩ := T.invSigned h1
    refine (r.split hb).mpr ⟨?_,(lowerChar _).mpr hc⟩
    rcases ha with ha | ha
    · exact (diagChar _ ha.down).mpr ha
    · exact (signD a).mp ((diagChar _ ha.down).mpr ha)

private theorem binomial2 {R : Type} [CommRing R] (x : R) (j : Nat) :
    ∃ u : R, 2*(1+x)^j =
      2 + 2*(@NatCast.natCast R Semiring.natCast j)*x + (@NatCast.natCast R Semiring.natCast j)*((@NatCast.natCast R Semiring.natCast j)-1)*x*x + x*x*x*u := by
  induction j with
  | zero => exact ⟨0,by rw [Semiring.pow_zero]; grind⟩
  | succ j ih =>
    obtain ⟨u, hu⟩ := ih
    refine ⟨u*(1+x) + (@NatCast.natCast R Semiring.natCast j)*((@NatCast.natCast R Semiring.natCast j)-1), ?_⟩
    rw [Semiring.pow_succ,←Semiring.mul_assoc, hu]
    grind

private theorem liftAux {R : Type} [CommRing R] (a h e t q z : R)
    (hq : q*2 = 1) (hz : 2*z = 2 + 2*a*(h*a*(1+a*e)) +
      a*(a-1)*(h*a*(1+a*e))*(h*a*(1+a*e)) +
      (h*a*(1+a*e))*(h*a*(1+a*e))*(h*a*(1+a*e))*t) :
    ∃ b : R, z = 1 + h*a*a*(1+a*b) := by
  let w := 1+a*e
  refine ⟨e + q*h*((a-1)*w*w + h*w*w*w*t), ?_⟩
  unfold w
  have ht := congrArg (fun v => q*v) hz

  grind

private theorem powMul {R : Type} [CommRing R] (x : R) (r j : Nat) :
    x^(r*j)=(x^r)^j := by
  induction j with
  | zero => rw [Nat.mul_zero,Semiring.pow_zero,Semiring.pow_zero]
  | succ j ih => rw [Nat.mul_succ,Semiring.pow_add,ih,Semiring.pow_succ]

private theorem liftPower (odd : n % 2 = 1) (p s : Nat) :
    ∃ e : Fin n, (1+(p:Fin n))^(p^s) = 1 + (p:Fin n)^s*p*(1+p*e) := by
  induction s with
  | zero => exact ⟨0,by rw [Nat.pow_zero,Semiring.pow_zero];grind⟩
  | succ s ih =>
    obtain ⟨e, he⟩ := ih
    obtain ⟨q, hq⟩ := twiceInverse odd
    rw [Nat.pow_succ, powMul, he, Semiring.pow_succ (p:Fin n)]
    obtain ⟨t,ht⟩ := binomial2 ((p:Fin n)^s*p*(1+p*e)) p
    exact liftAux (p:Fin n) ((p:Fin n)^s) e t q ((1+(p:Fin n)^s*p*(1+p*e))^p) hq ht

private theorem powerDigits (odd : n % 2 = 1) (p s j : Nat) :
    ∃ e : Fin n, (1+(p:Fin n))^(p^s*j) - 1 =
        (p^(s+1):Nat) * ((j:Fin n)+p*e) := by
  obtain ⟨b,hb⟩ := liftPower odd p s
  rw [powMul, hb, Semiring.natCast_pow, Semiring.pow_succ (p:Fin n)]
  induction j with
  | zero => exact ⟨0,by rw [Semiring.pow_zero];grind⟩
  | succ j ih =>
    obtain ⟨e,he⟩ := ih
    rw [Semiring.pow_succ _ j]
    refine ⟨e + b + (p:Fin n)^s*((j:Fin n)+(p:Fin n)*e)*(1+(p:Fin n)*b),?_⟩
    grind

theorem idealChar {d : Nat} (hd : d ∣ n) (a : Fin n) :
    d ∣ a.val ↔ ∃ v : Fin n, a = (d:Fin n)*v := by
  constructor
  · rintro ⟨j,hj⟩
    exact ⟨(j:Fin n),by rw [←Semiring.natCast_mul,←hj,castVal]⟩
  · rintro ⟨v,rfl⟩
    have hm := (dvdCast (m:=d*v.val) hd).mpr (Nat.dvd_mul_right _ _)
    rw [Semiring.natCast_mul,castVal] at hm
    exact hm

private theorem checkDigit (d : Nat) (hd : 0 < d) (hp : d*p ∣ n)
    (j : Nat) (e : Fin n) :
    d*p ∣ ((d:Fin n)*((j:Fin n)+p*e)).val ↔ p ∣ j := by
  have hx : (d:Fin n)*((j:Fin n)+p*e) = (↑(d*(j+p*e.val)) : Fin n) := by
    rw [Semiring.natCast_mul, Semiring.natCast_add,Semiring.natCast_mul,castVal]
  rw [hx,dvdCast hp, Nat.mul_dvd_mul_iff_left hd, Nat.dvd_add_left (Nat.dvd_mul_right _ _)]

theorem levelLift (odd : n%2=1) (hp : 0 < p) (j s : Nat) (hd : p^(s+1) ∣ n) :
    principal p (s+1) ((1+(p:Fin n))^j) ↔ p^s ∣ j := by
  induction s with
  | zero =>
    obtain ⟨e,he⟩ := powerDigits odd p 0 j
    rw [Nat.pow_zero,Nat.one_mul] at he
    unfold principal
    exact iff_of_true ((idealChar hd _).mpr ⟨e*↑p+↑j,by rw [he]; grind⟩) (by simp)
  | succ s ih =>
    have ds : p^(s+1)*p ∣ n := by rw [←Nat.pow_succ];exact hd
    have dd := Nat.dvd_trans (Nat.dvd_mul_right _ _) ds
    by_cases h : p^s ∣ j
    · obtain ⟨m,rfl⟩ := h
      obtain ⟨e,he⟩ := powerDigits odd p s m
      unfold principal
      rw [he, Nat.pow_succ p (s+1),checkDigit _ (Nat.pow_pos hp) ds,
          Nat.pow_succ, Nat.mul_dvd_mul_iff_left (Nat.pow_pos hp)]
    · constructor
      · intro hh
        exact False.elim (h ((ih dd).mp (Nat.dvd_trans
          (Nat.pow_dvd_pow _ (Nat.le_succ _)) hh)))
      · intro hh
        exact False.elim (h (Nat.dvd_trans (Nat.pow_dvd_pow _ (Nat.le_succ _)) hh))

/-- Construct the exponent one digit at a time. -/
theorem principalPower (odd : n%2=1) (hp : 0 < p) (hn : n = p^(k+1))
    {a : Fin n} (h : principal p 1 a) : ∃ j : Nat, a = (1+(p:Fin n))^j := by
  let g : Fin n := 1+(p:Fin n)
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  have corr (s : Nat) : ∃ (j : Nat) (v : Fin n), a = g^j + (↑(p^(s+1)) : Fin n)*v := by
    induction s with
    | zero =>
      obtain ⟨u,hu⟩ := (idealChar (d:=p^1) (by simpa using dp) _).mp h
      exact ⟨0,u,by rw [Semiring.pow_zero]; grind⟩
    | succ s ih =>
      obtain ⟨j,v,hv⟩ := ih
      obtain ⟨e,he⟩ := powerDigits odd p s v.val
      rw [castVal] at he
      have hw : p ∣ (g^j - 1).val :=
        by simpa only [g,principal,Nat.zero_add,Nat.pow_one] using (levelLift (p:=p) odd hp j 0 (by simpa using dp)).mpr (by simp)
      obtain ⟨w,hw⟩ := (idealChar dp _).mp hw
      refine ⟨j+p^s*v.val, -e-w*(v+↑p*e), ?_⟩
      rw [Semiring.pow_add, Nat.pow_succ p (s+1), Semiring.natCast_mul]
      change g^(p^s*v.val) - 1 = _ at he
      grind
  obtain ⟨j,v,hv⟩ := corr k
  have zero : (↑n : Fin n) = 0 := by
    apply Fin.ext;rw [Fin.val_natCast];exact Nat.mod_self _
  rw [←hn,zero] at hv
  exact ⟨j, by change a=g^j; grind⟩

theorem oddTower (odd : n%2=1) (pr : Prime p) (hn : n = p^(k+1)) :
    Tower n p k (1+(p:Fin n)) := by
  have hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  refine ⟨pr,hn,fun _ h => principalPower odd hp hn h,fun j s hs => ?_⟩
  exact levelLift odd hp j s (by rw [hn];exact Nat.pow_dvd_pow _ (by omega))

/-- General signed congruence classification of the entire root class. -/
theorem signedDepths (r : Stable f) (pr : Prime p) (hn : n = p^(k+1))
    (B : Retains f p) :
    ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧
      ∀ a c : Fin n, f a c = f 1 0 ↔ signed p s a ∧ p^d ∣ c.val :=
  rootClass r (oddTower r.odd pr hn) B

#print axioms signedDepths

end ABC168
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k : Nat} [NeZero n] {Y : Type}
variable {f : Fin n → Fin n → Y}
variable {x y u v : Fin n}

def Same (p s d : Nat) (x y u v : Fin n) : Prop :=
  ∃ a : Fin n, signed p s a ∧ p^d ∣ (u-a*x).val ∧ p^d ∣ (v-a*y).val

theorem Stable.rootMove (r : Stable f) {b : Fin n} (hb : x*b=1) :
    f u v = f x y ↔ f (b*u) (x*v-y*u) = f 1 0 := by
  constructor
  · intro h
    have h₁ := r.scale (a:=b) (b:=x) (by grind) h
    have h₂ := r.lower (-x*y) h₁
    grind
  · intro h
    have h₁ := r.scale hb (r.lower (x*y) h)
    grind

theorem Stable.classifyFirst (r : Stable f) (dd : p^d ∣ n)
    (hs : s ≤ d) (R : ∀ a c : Fin n, f a c = f 1 0 ↔ signed p s a ∧ p^d ∣ c.val)
    {b : Fin n} (hb : x*b=1) :
    f u v = f x y ↔ Same p s d x y u v := by
  rw [r.rootMove hb, R]
  constructor
  · rintro ⟨h,h'⟩
    obtain ⟨t,ht⟩ := (idealChar dd _).mp h'
    exact ⟨b*u,h,(idealChar dd _).mpr ⟨0,by grind⟩,(idealChar dd _).mpr ⟨b*t,by grind⟩⟩
  · rintro ⟨a,ha,dx,dy⟩
    obtain ⟨i,hi⟩ := (idealChar dd _).mp dx
    obtain ⟨j,hj⟩ := (idealChar dd _).mp dy
    refine ⟨?_,(idealChar dd _).mpr ⟨x*j-y*i,by grind⟩⟩
    obtain ⟨m,hm⟩ := Nat.pow_dvd_pow p hs
    have em : (↑(p^d) : Fin n) = ↑(p^s)*(m:Fin n) := by rw [←Semiring.natCast_mul,←hm]
    have ds := Nat.dvd_trans (Nat.pow_dvd_pow p hs) dd
    rcases ha with h|h
    · obtain ⟨l,hl⟩ := (idealChar ds _).mp h
      exact .inl ((idealChar ds _).mpr ⟨l+b*↑m*i,by grind⟩)
    · obtain ⟨l,hl⟩ := (idealChar ds _).mp h
      exact .inr ((idealChar ds _).mpr ⟨l-b*↑m*i,by grind⟩)


def Primitive (x y : Fin n) : Prop :=
  (∃ b : Fin n, x*b=1) ∨ (∃ b : Fin n, y*b=1)

theorem classifyPairs (r : Stable f) (pr : Prime p) (hn : n=p^(k+1)) (B : Retains f p) :
    ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧
      ∀ x y u v : Fin n, Primitive x y → (f u v = f x y ↔ Same p s d x y u v) := by
  obtain ⟨s,d,lo,sd,hi,R⟩ := signedDepths r pr hn B
  have dd : p^d ∣ n := by rw [hn];exact Nat.pow_dvd_pow p hi
  refine ⟨s,d,lo,sd,hi,fun x y u v h => ?_⟩
  rcases h with ⟨b,hb⟩|⟨b,hb⟩
  · exact r.classifyFirst dd sd R hb
  · have eq : f u v = f x y ↔ f v u = f y x := ⟨r.swap,r.swap⟩
    rw [eq,r.classifyFirst dd sd R hb]
    exact ⟨fun ⟨a,h₁,h₂,h₃⟩ => ⟨a,h₁,h₃,h₂⟩, fun ⟨a,h₁,h₂,h₃⟩ => ⟨a,h₁,h₃,h₂⟩⟩

#print axioms classifyPairs


theorem Prime.remove (pr : Prime p) (a b s : Nat) (na : ¬ p ∣ a) (h : p^s ∣ a*b) :
    p^s ∣ b := by
  induction s generalizing b with
  | zero => simp
  | succ s ih =>
    have h' : p ∣ a*b := Nat.dvd_trans (by simpa using (Nat.pow_dvd_pow p (by omega : 1 ≤ s+1))) h
    obtain ⟨t,rfl⟩ := (pr.prod _ _ h').resolve_left na
    rw [Nat.pow_succ,Nat.mul_comm (p^s),←Nat.mul_assoc,Nat.mul_comm a p,Nat.mul_assoc,
      Nat.mul_dvd_mul_iff_left (Nat.lt_trans Nat.zero_lt_one pr.gt)] at h
    rw [Nat.pow_succ,Nat.mul_comm (p^s)]
    exact Nat.mul_dvd_mul_left _ (ih t h)

theorem signedSquare (pr : Prime p) (odd : n % 2 = 1) (dp : p ∣ n) (ds : p^s ∣ n)
    {a : Fin n} (h : p^s ∣ (a*a-1).val) : signed p s a := by
  have h' : p^s ∣ (a-1).val*(-a-1).val := by
    rw [←dvdCast ds,Semiring.natCast_mul,castVal,castVal]
    obtain ⟨i,hi⟩ := (idealChar ds _).mp h
    exact (idealChar ds _).mpr ⟨-i,by grind⟩
  by_cases ha : p ∣ (a-1).val
  · have ne : ¬p ∣ (-a-1).val := by
      intro hb
      obtain ⟨i,hi⟩ := (idealChar dp _).mp ha
      obtain ⟨j,hj⟩ := (idealChar dp _).mp hb
      obtain ⟨z,hz⟩ := twiceInverse odd
      have h1 := (idealChar dp 1).mpr ⟨-z*(i+j),by grind⟩
      have hp := pr.gt
      have nn := Nat.le_of_dvd (Nat.pos_of_ne_zero (NeZero.ne n)) dp
      have one : (1 : Fin n).val = 1 := by change 1 % n = 1;exact Nat.mod_eq_of_lt (by omega)
      rw [one] at h1
      exact (Nat.ne_of_gt hp) (Nat.eq_one_of_dvd_one h1)
    exact .inl (pr.remove _ _ s ne (by rw [Nat.mul_comm];exact h'))
  · exact .inr (pr.remove _ _ s ha h')


def TripleLine (p s d : Nat) (x y u v : Fin n) : Prop :=
  p^s ∣ (u*u-x*x).val ∧ p^s ∣ (v*v-y*y).val ∧
  p^s ∣ (u*v-x*y).val ∧ p^d ∣ (x*v-y*u).val

theorem reading (pr : Prime p) (odd : n % 2 = 1) (dp : p ∣ n) (dd : p^d ∣ n)
    (sd : s ≤ d) (prim : Primitive x y) :
    Same p s d x y u v ↔ TripleLine p s d x y u v := by
  have ds := Nat.dvd_trans (Nat.pow_dvd_pow p sd) dd
  constructor
  · rintro ⟨a,h,dx,dy⟩
    obtain ⟨i,hi⟩ := (idealChar dd _).mp dx
    obtain ⟨j,hj⟩ := (idealChar dd _).mp dy
    obtain ⟨l,hl⟩ := (idealChar ds _).mp (Nat.dvd_trans (Nat.pow_dvd_pow p sd) dx)
    obtain ⟨m,hm⟩ := (idealChar ds _).mp (Nat.dvd_trans (Nat.pow_dvd_pow p sd) dy)
    have hs : ∃ t : Fin n, a*a-1 = (↑(p^s):Fin n)*t := by
      rcases h with h|h
      · obtain ⟨t,ht⟩ := (idealChar ds _).mp h
        exact ⟨t*(a+1),by grind⟩
      · obtain ⟨t,ht⟩ := (idealChar ds _).mp h
        exact ⟨t*(1-a),by grind⟩
    obtain ⟨t,ht⟩ := hs
    exact ⟨(idealChar ds _).mpr ⟨l*(u+a*x)+t*x*x,by grind⟩,
      (idealChar ds _).mpr ⟨m*(v+a*y)+t*y*y,by grind⟩,
      (idealChar ds _).mpr ⟨l*v+a*x*m+t*x*y,by grind⟩,
      (idealChar dd _).mpr ⟨x*j-y*i,by grind⟩⟩
  · rintro ⟨dx,dy,_,det⟩
    obtain ⟨i,hi⟩ := (idealChar dd _).mp det
    rcases prim with ⟨b,hb⟩|⟨b,hb⟩
    · obtain ⟨t,ht⟩ := (idealChar ds _).mp dx
      exact ⟨u*b,signedSquare pr odd dp ds ((idealChar ds _).mpr ⟨t*b*b,by grind⟩),
        (idealChar dd _).mpr ⟨0,by grind⟩, (idealChar dd _).mpr ⟨b*i,by grind⟩⟩
    · obtain ⟨t,ht⟩ := (idealChar ds _).mp dy
      exact ⟨v*b,signedSquare pr odd dp ds ((idealChar ds _).mpr ⟨t*b*b,by grind⟩),
        (idealChar dd _).mpr ⟨-b*i,by grind⟩, (idealChar dd _).mpr ⟨0,by grind⟩⟩

theorem classifyTripleLines (r : Stable f) (pr : Prime p) (hn : n=p^(k+1)) (B : Retains f p) :
    ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧
      ∀ x y u v : Fin n, Primitive x y → (f u v = f x y ↔ TripleLine p s d x y u v) := by
  obtain ⟨s,d,lo,sd,hi,R⟩ := classifyPairs r pr hn B
  have dd : p^d ∣ n := by rw [hn];exact Nat.pow_dvd_pow p hi
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  exact ⟨s,d,lo,sd,hi,fun x y u v h => (R _ _ _ _ h).trans (reading pr r.odd dp dd sd h)⟩
#print axioms classifyTripleLines
end ABC168

namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k : Nat} [NeZero n] {Y : Type} {f : Fin n → Fin n → Y}
variable {x y u v : Fin n}

def FLine (p s d : Nat) (t x y u v : Fin n) : Prop :=
  p^s ∣ (u*v-x*y).val ∧
  p^s ∣ (t*(v*v-u*u)-t*(y*y-x*x)).val ∧
  p^s ∣ (t*(u*u+v*v)-t*(x*x+y*y)).val ∧
  p^d ∣ (x*v-y*u).val

theorem fReading (ds : p^s ∣ n) {t : Fin n} (ht : t*2=1) :
    TripleLine p s d x y u v ↔ FLine p s d t x y u v := by
  constructor
  · rintro ⟨dx,dy,xy,det⟩
    obtain ⟨a,ha⟩ := (idealChar ds _).mp dx
    obtain ⟨b,hb⟩ := (idealChar ds _).mp dy
    exact ⟨xy,(idealChar ds _).mpr ⟨t*(b-a),by grind⟩,(idealChar ds _).mpr ⟨t*(a+b),by grind⟩,det⟩
  · rintro ⟨xy,diff,sum,det⟩
    obtain ⟨a,ha⟩ := (idealChar ds _).mp diff
    obtain ⟨b,hb⟩ := (idealChar ds _).mp sum
    exact ⟨(idealChar ds _).mpr ⟨b-a,by grind⟩,(idealChar ds _).mpr ⟨a+b,by grind⟩,xy,det⟩

theorem classifyF (r : Stable f) (pr : Prime p) (hn : n=p^(k+1)) (B : Retains f p) :
    ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧
      ∀ t x y u v : Fin n, t*2=1 → Primitive x y → (f u v = f x y ↔ FLine p s d t x y u v) := by
  obtain ⟨s,d,lo,sd,hi,R⟩ := classifyTripleLines r pr hn B
  have ds : p^s ∣ n := by rw [hn];exact Nat.pow_dvd_pow p (Nat.le_trans sd hi)
  exact ⟨s,d,lo,sd,hi,fun t x y u v ht h => (R _ _ _ _ h).trans (fReading ds ht)⟩

#print axioms classifyF
end ABC168
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k : Nat} [NeZero n] {Y : Type} {f : Fin n → Fin n → Y}
variable {x y u v : Fin n}

/-- A unit modulo a prime power is precisely a nonzero residue at the base prime. -/
theorem unitChar (pr : Prime p) (hn : n=p^(k+1)) (a : Fin n) :
    (∃ b : Fin n, a*b=1) ↔ ¬ p ∣ a.val := by
  have zero : (↑n : Fin n) = 0 := by
    apply Fin.ext;rw [Fin.val_natCast];exact Nat.mod_self _
  constructor
  · rintro ⟨b,hb⟩ h
    have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
    obtain ⟨i,hi⟩ := (idealChar dp _).mp h
    have h1 := (idealChar dp 1).mpr ⟨i*b,by grind⟩
    have hp := pr.gt
    have nn := Nat.le_of_dvd (Nat.pos_of_ne_zero (NeZero.ne n)) dp
    have one : (1 : Fin n).val = 1 := by change 1 % n = 1;exact Nat.mod_eq_of_lt (by omega)
    rw [one] at h1
    exact (Nat.ne_of_gt hp) (Nat.eq_one_of_dvd_one h1)
  · intro h
    let P (j : Nat) := ∃ b : Fin n, a*b = j
    have add (i j : Nat) (hj : P j) : P (i+j) ↔ P i := by
      obtain ⟨b,hb⟩ := hj
      exact ⟨fun ⟨c,hc⟩ => ⟨c-b,by grind⟩,fun ⟨c,hc⟩ => ⟨c+b,by grind⟩⟩
    obtain ⟨d,_,hd,R⟩ := periodDivisor P (Nat.pos_of_ne_zero (NeZero.ne n))
      ⟨0,by grind⟩ ⟨0,by grind⟩ add
    have da := (R a.val).mp ⟨1,by rw [castVal];grind⟩
    rw [hn] at hd
    obtain ⟨j,hj,rfl⟩ := pr.divPow hd
    have h0 : j=0 := by
      by_cases h1 : 1 ≤ j
      · exact False.elim (h (Nat.dvd_trans (by simpa using (Nat.pow_dvd_pow p h1)) da))
      · omega
    obtain ⟨b,hb⟩ := (R 1).mpr (by simp [h0])
    exact ⟨b,by grind⟩

theorem primitiveChar (pr : Prime p) (hn : n=p^(k+1)) (a b : Fin n) :
    Primitive a b ↔ ¬ (p ∣ a.val ∧ p ∣ b.val) := by
  rw [Primitive,unitChar pr hn,unitChar pr hn]
  grind

/-- Positive branch lists, allowing the empty list at the seed. No inverse moves. -/
inductive Reach : Fin n → Fin n → Prop where
  | seed : Reach 1 3
  | A {a b} : Reach a b → Reach a (2*a+b)
  | B {a b} : Reach a b → Reach b (a+2*b)
  | C {a b} : Reach a b → Reach b (2*b-a)

theorem Reach.lower (odd : n%2=1) (r : Reach x y) (t : Fin n) :
    Reach x (t*x+y) := by
  have many (j : Nat) : Reach x (↑j*2*x+y) := by
    induction j with
    | zero => rw [show (↑(0:Nat):Fin n)*2*x+y=y by grind]; exact r
    | succ j ih =>
      rw [show (↑(j+1):Fin n)*2*x+y=2*x+(↑j*2*x+y) by grind]
      exact ih.A
  obtain ⟨d,hd⟩ := twiceInverse odd
  have h := many (t*d).val
  rw [castVal,show t*d*2*x+y=t*x+y by grind] at h
  exact h

theorem Reach.swap (odd : n%2=1) (r : Reach x y) : Reach y x := by
  have h := r.B.lower odd (-2)
  rw [show -2*y+(x+2*y)=x by grind] at h
  exact h

theorem Reach.upper (odd : n%2=1) (r : Reach x y) (t : Fin n) :
    Reach (t*y+x) y := ((r.swap odd).lower odd t).swap odd

theorem reachFirst (odd : n%2=1) {b : Fin n} (hb : x*b=1) (y : Fin n) :
    Reach x y := by
  have e : @Reach n _ 1 1 := by
    have h := Reach.lower odd Reach.seed (-2)
    rw [show (-2:Fin n)*1+3=1 by grind] at h
    exact h
  have h := e.upper odd (x-1)
  rw [show (x-1)*1+1=x by grind] at h
  have h' := h.lower odd ((y-1)*b)
  rw [show (y-1)*b*x+1=y by grind] at h'
  exact h'

theorem Primitive.reached (odd : n%2=1) (h : Primitive x y) : Reach x y := by
  rcases h with ⟨b,hb⟩|⟨b,hb⟩
  · exact reachFirst odd hb y
  · exact (reachFirst odd hb x).swap odd

theorem Reach.primitive (pr : Prime p) (hn : n=p^(k+1)) (h : Reach x y) :
    Primitive x y := by
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  induction h with
  | seed => exact .inl ⟨1,by grind⟩
  | @A a b _ ih =>
    rw [primitiveChar pr hn] at *
    rintro ⟨x1,x2⟩
    obtain ⟨i,hi⟩ := (idealChar dp _).mp x1
    obtain ⟨j,hj⟩ := (idealChar dp _).mp x2
    exact ih ⟨x1,(idealChar dp _).mpr ⟨j-2*i,by grind⟩⟩
  | @B a b _ ih =>
    rw [primitiveChar pr hn] at *
    rintro ⟨x1,x2⟩
    obtain ⟨i,hi⟩ := (idealChar dp _).mp x1
    obtain ⟨j,hj⟩ := (idealChar dp _).mp x2
    exact ih ⟨(idealChar dp _).mpr ⟨j-2*i,by grind⟩,x1⟩
  | @C a b _ ih =>
    rw [primitiveChar pr hn] at *
    rintro ⟨x1,x2⟩
    obtain ⟨i,hi⟩ := (idealChar dp _).mp x1
    obtain ⟨j,hj⟩ := (idealChar dp _).mp x2
    exact ih ⟨(idealChar dp _).mpr ⟨2*i-j,by grind⟩,x1⟩

theorem reach_iff (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1)) :
    Reach x y ↔ ¬ (p ∣ x.val ∧ p ∣ y.val) :=
  Iff.trans ⟨Reach.primitive pr hn,Primitive.reached odd⟩ (primitiveChar pr hn _ _)

theorem classifyReach (r : Stable f) (pr : Prime p) (hn : n=p^(k+1)) (B : Retains f p) :
    ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧
      ∀ t x y u v : Fin n, t*2=1 → Reach x y → Reach u v →
      (f u v = f x y ↔ FLine p s d t x y u v) := by
  obtain ⟨s,d,lo,sd,hi,R⟩ := classifyF r pr hn B
  exact ⟨s,d,lo,sd,hi,fun t x y u v ht h _ => R _ _ _ _ _ ht (h.primitive pr hn)⟩

#print axioms reach_iff
#print axioms classifyReach
end ABC168
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k : Nat} [NeZero n] {Y : Type}
variable {x y u v t : Fin n}

abbrev Point (n : Nat) := Fin n × Fin n × Fin n

def F (t a b : Fin n) : Point n := (a*b,t*(b*b-a*a),t*(a*a+b*b))

def A₃ : Point n → Point n :=
  fun (a,b,c) => (a-2*b+2*c,2*a-b+2*c,2*a-2*b+3*c)
def B₃ : Point n → Point n :=
  fun (a,b,c) => (a+2*b+2*c,2*a+b+2*c,2*a+2*b+3*c)
def C₃ : Point n → Point n :=
  fun (a,b,c) => (-a+2*b+2*c,-2*a+b+2*c,-2*a+2*b+3*c)

theorem seedF (ht : t*2=1) : F t 1 3 = (3,4,5) := by unfold F;grind
theorem stepA (ht : t*2=1) : A₃ (F t x y) = F t x (2*x+y) := by unfold F A₃;grind
theorem stepB (ht : t*2=1) : B₃ (F t x y) = F t y (x+2*y) := by unfold F B₃;grind
theorem stepC (ht : t*2=1) : C₃ (F t x y) = F t y (2*y-x) := by unfold F C₃;grind

inductive Visit : Point n → Prop where
  | seed : Visit (3,4,5)
  | A {z} : Visit z → Visit (A₃ z)
  | B {z} : Visit z → Visit (B₃ z)
  | C {z} : Visit z → Visit (C₃ z)

theorem Reach.visit (ht : t*2=1) (h : Reach x y) : Visit (F t x y) := by
  induction h with
  | seed => rw [seedF ht];exact Visit.seed
  | A _ ih => rw [←stepA ht];exact ih.A
  | B _ ih => rw [←stepB ht];exact ih.B
  | C _ ih => rw [←stepC ht];exact ih.C

theorem Visit.lift (ht : t*2=1) {z : Point n} (h : Visit z) :
    ∃ a b : Fin n, Reach a b ∧ z=F t a b := by
  induction h with
  | seed => exact ⟨1,3,Reach.seed,(seedF ht).symm⟩
  | A _ ih =>
    obtain ⟨a,b,h,rfl⟩ := ih
    exact ⟨a,2*a+b,h.A,stepA ht⟩
  | B _ ih =>
    obtain ⟨a,b,h,rfl⟩ := ih
    exact ⟨b,a+2*b,h.B,stepB ht⟩
  | C _ ih =>
    obtain ⟨a,b,h,rfl⟩ := ih
    exact ⟨b,2*b-a,h.C,stepC ht⟩

theorem reachableTriples (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1))
    (ht : t*2=1) (z : Point n) :
    Visit z ↔ ∃ a b : Fin n, ¬ (p ∣ a.val ∧ p ∣ b.val) ∧ z=F t a b := by
  constructor
  · intro h
    obtain ⟨a,b,hr,he⟩ := h.lift ht
    exact ⟨a,b,(reach_iff odd pr hn).mp hr,he⟩
  · rintro ⟨a,b,hr,rfl⟩
    exact ((reach_iff odd pr hn).mpr hr).visit ht

def eqBase (p : Nat) : Point n → Point n → Prop :=
  fun (a,b,c) (e,f,g) => p ∣ (a-e).val ∧ p ∣ (b-f).val ∧ p ∣ (c-g).val

/-- Record equalities tested only on reached triples and the original three matrices. -/
structure Compatible (p : Nat) (f : Point n → Y) : Prop where
  keep : ∀ {a b}, Visit a → Visit b → f a=f b → eqBase p a b
  moves : ∀ {a b}, Visit a → Visit b → f a=f b →
    f (A₃ a)=f (A₃ b) ∧ f (B₃ a)=f (B₃ b) ∧ f (C₃ a)=f (C₃ b)

variable {f : Point n → Y}

open Classical in
noncomputable def extended (f : Point n → Y) (t x y : Fin n) : Option Y :=
  if Reach x y then some (f (F t x y)) else none

theorem onReach (f : Point n → Y) (t : Fin n) (h : Reach x y) :
    extended f t x y=some (f (F t x y)) := by simp [extended,h]

theorem offReach (f : Point n → Y) (t : Fin n) (h : ¬Reach x y) :
    extended f t x y=none := by simp [extended,h]

theorem Reach.undoA (odd : n%2=1) (h : Reach x (2*x+y)) : Reach x y := by
  have l := h.lower odd (-2)
  rw [show -2*x+(2*x+y)=y by grind] at l
  exact l

theorem Reach.undoB (odd : n%2=1) (h : Reach y (x+2*y)) : Reach x y := by
  rw [show x+2*y=2*y+x by grind] at h
  exact (h.undoA odd).swap odd

theorem extendedStep (odd : n%2=1) (ht : t*2=1) (cf : Compatible p f)
    (h : extended f t x y=extended f t u v) :
    extended f t x (2*x+y)=extended f t u (2*u+v) ∧
    extended f t y (x+2*y)=extended f t v (u+2*v) := by
  by_cases xy : Reach x y <;> by_cases uv : Reach u v
  · rw [onReach f t xy,onReach f t uv] at h
    obtain ⟨a,b,_⟩ := cf.moves (xy.visit ht) (uv.visit ht) (Option.some.inj h)
    rw [stepA ht,stepA ht] at a
    rw [stepB ht,stepB ht] at b
    rw [onReach f t xy.A,onReach f t uv.A,onReach f t xy.B,onReach f t uv.B,a,b]
    exact ⟨rfl,rfl⟩
  · rw [onReach f t xy,offReach f t uv] at h;contradiction
  · rw [offReach f t xy,onReach f t uv] at h;contradiction
  · exact ⟨(offReach f t (fun h => xy (h.undoA odd))).trans
            (offReach f t (fun h => uv (h.undoA odd))).symm,
           (offReach f t (fun h => xy (h.undoB odd))).trans
            (offReach f t (fun h => uv (h.undoB odd))).symm⟩

theorem Reach.neg (odd : n%2=1) (h : Reach x y) : Reach (-x) (-y) := by
  have rotate {x y : Fin n} (h : Reach x y) : Reach (-y) x := by
    have l := ((h.upper odd (-1)).lower odd 1).upper odd (-1)
    rw [show 1*(-1*y+x)+y=x by grind,show -1*x+(-1*y+x) = -y by grind] at l
    exact l
  exact rotate (rotate h)

theorem extendedRetains (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (dp : p ∣ n)
    (cf : Compatible p f) : Retains (extended f t) p := by
  have r : @Reach n _ 1 0 := reachFirst odd (b:=1) (by grind) _
  constructor
  · intro a b
    by_cases h : Reach a b
    · rw [onReach f t (h.neg odd),onReach f t h,show F t (-a) (-b)=F t a b by unfold F;grind]
    · have h' : ¬ Reach (-a) (-b) := by
        intro hn
        have hh := hn.neg odd
        rw [show - -a=a by grind,show - -b=b by grind] at hh
        exact h hh
      rw [offReach f t h',offReach f t h]
  · intro a c h
    by_cases hc : Reach a c
    · rw [onReach f t hc,onReach f t r] at h
      obtain ⟨x1,x2,x3⟩ := cf.keep (hc.visit ht) (r.visit ht) (Option.some.inj h)
      obtain ⟨i,hi⟩ := (idealChar dp _).mp x1
      obtain ⟨j,hj⟩ := (idealChar dp _).mp x2
      obtain ⟨l,hl⟩ := (idealChar dp _).mp x3
      have ds : p^1 ∣ n := by simpa using dp
      have hq : p^1 ∣ (a*a-1).val := by
        apply (idealChar ds _).mpr
        exact ⟨l-j,by simp only [Nat.pow_one];grind⟩
      exact ⟨signedSquare pr odd dp ds hq,(idealChar dp _).mpr ⟨i*a-c*(l-j),by grind⟩⟩
    · rw [offReach f t hc,onReach f t r] at h;contradiction

theorem classifyABC (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (cf : Compatible p f) :
    ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧
      ∀ x y u v : Fin n, Reach x y → Reach u v →
      (f (F t u v) = f (F t x y) ↔ FLine p s d t x y u v) := by
  have stable : Stable (extended f t) :=
    ⟨odd,fun h => (extendedStep odd ht cf h).1,fun h => (extendedStep odd ht cf h).2⟩
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  obtain ⟨s,d,lo,sd,hi,R⟩ := classifyReach stable pr hn (extendedRetains odd ht pr dp cf)
  refine ⟨s,d,lo,sd,hi,fun x y u v hx hu => ?_⟩
  have h := R t x y u v ht hx hu
  rw [onReach f t hx,onReach f t hu,Option.some.injEq] at h
  exact h

#print axioms reachableTriples
#print axioms classifyABC
end ABC168
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k : Nat} [NeZero n] {Y : Type}
variable {x y u v w z t : Fin n}

theorem negMul {h : Nat} (hd : h ∣ n) {x : Fin n} (hx : h ∣ x.val) :
    h ∣ (-x).val := by
  obtain ⟨a,ha⟩ := (idealChar hd _).mp hx
  exact (idealChar hd _).mpr ⟨-a,by grind⟩

theorem TripleLine.symm (r : TripleLine p s d x y u v) (ds : p^s ∣ n) (dd : p^d ∣ n) :
    TripleLine p s d u v x y := by
  obtain ⟨a,b,c,e⟩ := r
  have s1 := negMul ds a
  have s2 := negMul ds b
  have s3 := negMul ds c
  have s4 := negMul dd e
  unfold TripleLine
  rw [show x*x-u*u= -(u*u-x*x) by grind,show y*y-v*v= -(v*v-y*y) by grind,
      show x*y-u*v= -(u*v-x*y) by grind,show u*y-v*x= -(x*v-y*u) by grind]
  exact ⟨s1,s2,s3,s4⟩

theorem sumDif {h : Nat} (hd : h ∣ n) {x y z : Fin n} (a : h ∣ (y-x).val)
    (b : h ∣ (z-y).val) : h ∣ (z-x).val := by
  obtain ⟨i,hi⟩ := (idealChar hd _).mp a
  obtain ⟨j,hj⟩ := (idealChar hd _).mp b
  exact (idealChar hd _).mpr ⟨i+j,by grind⟩

theorem TripleLine.trans (r : TripleLine p s d x y u v) (r' : TripleLine p s d u v w z)
    (ds : p^s ∣ n) (dd : p^d ∣ n) (hu : Primitive u v) :
    TripleLine p s d x y w z := by
  obtain ⟨a,b,c,e⟩ := r
  obtain ⟨a',b',c',e'⟩ := r'
  refine ⟨sumDif ds a a',sumDif ds b b',sumDif ds c c',?_⟩
  obtain ⟨i,hi⟩ := (idealChar dd _).mp e
  obtain ⟨j,hj⟩ := (idealChar dd _).mp e'
  rcases hu with ⟨l,hl⟩|⟨l,hl⟩
  · exact (idealChar dd _).mpr ⟨l*(x*j+w*i),by grind⟩
  · exact (idealChar dd _).mpr ⟨l*(y*j+z*i),by grind⟩

theorem equalRead (ht : t*2=1) (prim : Primitive x y)
    (h : F t x y=F t u v) : TripleLine p s d x y u v := by
  simp only [F,Prod.mk.injEq] at h
  obtain ⟨a,b,c⟩ := h
  have fx : u*u=x*x := by grind
  have fy : v*v=y*y := by grind
  have det : x*v-y*u=0 := by
    rcases prim with ⟨l,hl⟩|⟨l,hl⟩
    · have zz : x*(x*v-y*u)=0 := by grind
      grind
    · have zz : y*(x*v-y*u)=0 := by grind
      grind
  unfold TripleLine
  rw [fx,fy,←a,det,show x*x-x*x=0 by grind,show y*y-y*y=0 by grind,show x*y-x*y=0 by grind]
  simp

theorem TripleLine.moves (r : TripleLine p s d x y u v) (ds : p^s ∣ n) (dd : p^d ∣ n) :
    TripleLine p s d x (2*x+y) u (2*u+v) ∧
    TripleLine p s d y (x+2*y) v (u+2*v) ∧
    TripleLine p s d y (2*y-x) v (2*v-u) := by
  obtain ⟨a,b,c,e⟩ := r
  obtain ⟨i,hi⟩ := (idealChar ds _).mp a
  obtain ⟨j,hj⟩ := (idealChar ds _).mp b
  obtain ⟨l,hl⟩ := (idealChar ds _).mp c
  obtain ⟨m,hm⟩ := (idealChar dd _).mp e
  exact ⟨⟨a,(idealChar ds _).mpr ⟨4*i+4*l+j,by grind⟩,
      (idealChar ds _).mpr ⟨2*i+l,by grind⟩,(idealChar dd _).mpr ⟨m,by grind⟩⟩,
    ⟨b,(idealChar ds _).mpr ⟨i+4*l+4*j,by grind⟩,
      (idealChar ds _).mpr ⟨l+2*j,by grind⟩,(idealChar dd _).mpr ⟨-m,by grind⟩⟩,
    ⟨b,(idealChar ds _).mpr ⟨i-4*l+4*j,by grind⟩,
      (idealChar ds _).mpr ⟨2*j-l,by grind⟩,(idealChar dd _).mpr ⟨m,by grind⟩⟩⟩

def Reads (p s d : Nat) (t : Fin n) (f : Point n → Y) :=
  ∀ x y u v : Fin n, Reach x y → Reach u v →
      (f (F t u v) = f (F t x y) ↔ FLine p s d t x y u v)

theorem Reads.compatible {f : Point n → Y} (R : Reads p s d t f) (ht : t*2=1)
    (lo : 1 ≤ s) (sd : s ≤ d) (dd : p^d ∣ n) : Compatible p f := by
  have ds := Nat.dvd_trans (Nat.pow_dvd_pow p sd) dd
  have ps : p ∣ p^s := by simpa using Nat.pow_dvd_pow p lo
  constructor
  · intro a b ha hb h
    obtain ⟨x,y,hx,rfl⟩ := hb.lift ht
    obtain ⟨u,v,hu,rfl⟩ := ha.lift ht
    obtain ⟨a,b,c,_⟩ := (R _ _ _ _ hx hu).mp h
    exact ⟨Nat.dvd_trans ps a,Nat.dvd_trans ps b,Nat.dvd_trans ps c⟩
  · intro a b ha hb h
    obtain ⟨x,y,hx,rfl⟩ := hb.lift ht
    obtain ⟨u,v,hu,rfl⟩ := ha.lift ht
    have r := (fReading ds ht).mpr ((R _ _ _ _ hx hu).mp h)
    obtain ⟨a,b,c⟩ := r.moves ds dd
    rw [stepA ht,stepA ht,stepB ht,stepB ht,stepC ht,stepC ht]
    exact ⟨(R _ _ _ _ hx.A hu.A).mpr ((fReading ds ht).mp a),
           (R _ _ _ _ hx.B hu.B).mpr ((fReading ds ht).mp b),
           (R _ _ _ _ hx.C hu.C).mpr ((fReading ds ht).mp c)⟩

theorem iffABC (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (f : Point n → Y) :
    Compatible p f ↔ ∃ s d : Nat, 1 ≤ s ∧ s ≤ d ∧ d ≤ k+1 ∧ Reads p s d t f := by
  constructor
  · exact classifyABC odd ht pr hn
  · rintro ⟨s,d,lo,sd,hi,R⟩
    exact R.compatible ht lo sd (by rw [hn]; exact Nat.pow_dvd_pow p hi)

/-- Use the membership predicate of a cell as its label. -/
def cell (p s d : Nat) (t : Fin n) (a : Point n) (u v : Fin n) :=
  ∃ x y : Fin n, Reach x y ∧ a=F t x y ∧ TripleLine p s d x y u v

theorem cellEval (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1)) (ds : p^s ∣ n)
    (dd : p^d ∣ n) (hx : Reach x y) :
    cell p s d t (F t x y) u v ↔ TripleLine p s d x y u v := by
  constructor
  · rintro ⟨a,b,hb,h,r⟩
    exact (equalRead ht (hx.primitive pr hn) h).trans r ds dd (hb.primitive pr hn)
  · exact fun h => ⟨x,y,hx,rfl,h⟩

theorem realizes (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (sd : s ≤ d) (hi : d ≤ k+1) : Reads p s d t (cell p s d t) := by
  have dd : p^d ∣ n := by rw [hn]; exact Nat.pow_dvd_pow p hi
  have ds := Nat.dvd_trans (Nat.pow_dvd_pow p sd) dd
  intro x y u v hx hu
  rw [← fReading ds ht]
  constructor
  · intro he
    have hh : cell p s d t (F t u v) u v :=
      ⟨u,v,hu,rfl,equalRead ht (hu.primitive pr hn) rfl⟩
    rw [he] at hh
    exact (cellEval ht pr hn ds dd hx).mp hh
  · intro r
    funext a b
    apply propext
    rw [cellEval ht pr hn ds dd hu,cellEval ht pr hn ds dd hx]
    exact ⟨fun h => r.trans h ds dd (hu.primitive pr hn),
      fun h => (r.symm ds dd).trans h ds dd (hx.primitive pr hn)⟩

theorem allDepths (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (lo : 1 ≤ s) (sd : s ≤ d) (hi : d ≤ k+1) :
    Compatible p (cell p s d t) ∧ Reads p s d t (cell p s d t) := by
  have h := realizes ht pr hn sd hi
  exact ⟨h.compatible ht lo sd (by rw [hn];exact Nat.pow_dvd_pow p hi),h⟩

#print axioms iffABC
#print axioms allDepths
end ABC168
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k s' d' : Nat} [NeZero n] {Y Z : Type}
variable {x y u v t : Fin n} {f : Point n → Y} {g : Point n → Z}

def Finer (f : Point n → Y) (g : Point n → Z) :=
  ∀ a b : Point n, Visit a → Visit b → f a=f b → g a=g b

theorem Reads.root (R : Reads p s d t f) (odd : n%2=1) (ht : t*2=1)
    (sd : s ≤ d) (dd : p^d ∣ n) (a b : Fin n) (hr : Reach a b) :
    f (F t a b)=f (F t 1 0) ↔ TripleLine p s d 1 0 a b := by
  have seed10 : @Reach n _ 1 0 := reachFirst odd (b:=1) (by grind) _
  exact (R _ _ _ _ seed10 hr).trans (fReading (Nat.dvd_trans (Nat.pow_dvd_pow p sd) dd) ht).symm

theorem readLower (sd : s ≤ d) (dd : p^d ∣ n) (b : Fin n) :
    TripleLine p s d 1 0 1 b ↔ p^d ∣ b.val := by
  have ds := Nat.dvd_trans (Nat.pow_dvd_pow p sd) dd
  constructor
  · intro h
    have e := h.2.2.2
    rw [show 1*b-0*1=b by grind] at e
    exact e
  · intro h
    obtain ⟨i,hi⟩ := (idealChar ds _).mp (Nat.dvd_trans (Nat.pow_dvd_pow p sd) h)
    exact ⟨(idealChar ds _).mpr ⟨0,by grind⟩,(idealChar ds _).mpr ⟨b*i,by grind⟩,
      (idealChar ds _).mpr ⟨i,by grind⟩,by rw [show 1*b-0*1=b by grind]; exact h⟩

theorem readScale (odd : n%2=1) (pr : Prime p) (dp : p ∣ n) (hn : n=p^(k+1))
    (sd : s ≤ d) (dd : p^d ∣ n) {a : Fin n} (ha : p ∣ a.val) :
    TripleLine p s d 1 0 (1+a) 0 ↔ p^s ∣ a.val := by
  have ds := Nat.dvd_trans (Nat.pow_dvd_pow p sd) dd
  constructor
  · intro h
    have na : ¬ p ∣ (2+a).val := by
      intro h2
      obtain ⟨i,hi⟩ := (idealChar dp _).mp h2
      obtain ⟨j,hj⟩ := (idealChar dp _).mp ha
      obtain ⟨z,hz⟩ := twiceInverse odd
      exact ((unitChar pr hn 1).mp ⟨1,by grind⟩) ((idealChar dp _).mpr ⟨(i-j)*z,by grind⟩)
    apply pr.remove (2+a).val a.val s na
    rw [←dvdCast ds,Semiring.natCast_mul,castVal,castVal,
      show (2+a)*a=(1+a)*(1+a)-1*1 by grind]
    exact h.1
  · intro h
    obtain ⟨i,hi⟩ := (idealChar ds _).mp h
    exact ⟨(idealChar ds _).mpr ⟨(2+a)*i,by grind⟩,(idealChar ds _).mpr ⟨0,by grind⟩,
      (idealChar ds _).mpr ⟨0,by grind⟩,(idealChar dd _).mpr ⟨0,by grind⟩⟩

theorem orderABC (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (lo : 1 ≤ s) (sd : s ≤ d) (hi : d ≤ k+1) (sd' : s' ≤ d') (hi' : d' ≤ k+1)
    (Fh : Reads p s d t f) (Gh : Reads p s' d' t g) :
    Finer f g ↔ s' ≤ s ∧ d' ≤ d := by
  have dd : p^d ∣ n := by rw [hn];exact Nat.pow_dvd_pow p hi
  have dd' : p^d' ∣ n := by rw [hn];exact Nat.pow_dvd_pow p hi'
  have ds := Nat.dvd_trans (Nat.pow_dvd_pow p sd) dd
  have ds' := Nat.dvd_trans (Nat.pow_dvd_pow p sd') dd'
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  have hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  constructor
  · intro h
    have use (a b : Fin n) (hr : Reach a b) : TripleLine p s d 1 0 a b →
        TripleLine p s' d' 1 0 a b := by
      intro hab
      have h0 : @Reach n _ 1 0 := reachFirst odd (b:=1) (by grind) _
      exact (Gh.root odd ht sd' dd' a b hr).mp
        (h _ _ (hr.visit ht) (h0.visit ht) ((Fh.root odd ht sd dd a b hr).mpr hab))
    constructor
    · let a : Fin n := ↑(p^s)
      have ha : p^s ∣ a.val := (dvdCast ds).mpr (Nat.dvd_refl _)
      have pa : p ∣ a.val := Nat.dvd_trans (by simpa using Nat.pow_dvd_pow p lo) ha
      have pu : principal p 1 (1+a) := by
        unfold principal
        rw [show (1:Fin n)+a-1=a by grind,Nat.pow_one]
        exact pa
      obtain ⟨b,hb⟩ := (oddTower odd pr hn).invSigned (.inl pu)
      have H := (readScale odd pr dp hn sd' dd' pa).mp
        (use (1+a) 0 (reachFirst odd hb _) ((readScale odd pr dp hn sd dd pa).mpr ha))
      exact (Nat.pow_le_pow_iff_right pr.gt).mp
        (Nat.le_of_dvd (Nat.pow_pos hp) ((dvdCast ds').mp H))
    · let a : Fin n := ↑(p^d)
      have ha : p^d ∣ a.val := (dvdCast dd).mpr (Nat.dvd_refl _)
      have H := (readLower sd' dd' a).mp
        (use 1 a (reachFirst odd (b:=1) (by grind) _) ((readLower sd dd a).mpr ha))
      exact (Nat.pow_le_pow_iff_right pr.gt).mp
        (Nat.le_of_dvd (Nat.pow_pos hp) ((dvdCast dd').mp H))
  · rintro ⟨ss,ddle⟩ a b ha hb h
    obtain ⟨x,y,hx,rfl⟩ := hb.lift ht
    obtain ⟨u,v,hu,rfl⟩ := ha.lift ht
    obtain ⟨a,b,c,e⟩ := (Fh _ _ _ _ hx hu).mp h
    have S := Nat.pow_dvd_pow p ss
    exact (Gh _ _ _ _ hx hu).mpr ⟨Nat.dvd_trans S a,Nat.dvd_trans S b,Nat.dvd_trans S c,
      Nat.dvd_trans (Nat.pow_dvd_pow p ddle) e⟩

theorem uniqueABC (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (lo : 1 ≤ s) (sd : s ≤ d) (hi : d ≤ k+1)
    (lo' : 1 ≤ s') (sd' : s' ≤ d') (hi' : d' ≤ k+1)
    (Fh : Reads p s d t f) (Gh : Reads p s' d' t f) :
    s=s' ∧ d=d' := by
  have eq : Finer f f := fun _ _ _ _ h => h
  have H := (orderABC odd ht pr hn lo sd hi sd' hi' Fh Gh).mp eq
  have K := (orderABC odd ht pr hn lo' sd' hi' sd hi Gh Fh).mp eq
  omega

#print axioms orderABC
#print axioms uniqueABC
end ABC168
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k : Nat} [NeZero n] {Y : Type}
variable {x y u v t a b : Fin n} {f : Point n → Y}

theorem reduceMod {m : Nat} (dm : m ∣ n) (a b : Fin n) :
    m ∣ (a-b).val ↔ a.val%m=b.val%m := by
  constructor
  · intro h
    obtain ⟨i,hi⟩ := (idealChar dm _).mp h
    have hh : a=(↑(b.val+m*i.val) : Fin n) := by
      rw [Semiring.natCast_add,Semiring.natCast_mul,castVal,castVal]
      grind
    rw [hh,Fin.val_natCast,Nat.mod_mod_of_dvd _ dm,Nat.add_mul_mod_self_left]
  · intro h
    obtain ⟨i,j,hh⟩ := Nat.mod_eq_mod_iff.mp h
    have e := congrArg (fun z : Nat => (z : Fin n)) hh
    simp only [Semiring.natCast_add,Semiring.natCast_mul,castVal] at e
    exact (idealChar dm _).mpr ⟨↑j-↑i,by grind⟩

theorem reduceCast {m i : Nat} (dm : m ∣ n) (hi : i<m) :
    (↑i : Fin n).val % m=i := by
  rw [Fin.val_natCast,Nat.mod_mod_of_dvd _ dm,Nat.mod_eq_of_lt hi]

theorem scaleSign (pr : Prime p) (dp : p ∣ n) (ha : ¬ p ∣ a.val) :
    (-a).val%p=p-a.val%p := by
  have hp : 0<p := Nat.lt_trans Nat.zero_lt_one pr.gt
  have eq : (a.val+(-a).val)%p=0 := by
    have vv : (↑(a.val+(-a).val) : Fin n) = 0 := by rw [Semiring.natCast_add,castVal,castVal];grind
    have vv' := congrArg Fin.val vv
    rw [Fin.val_natCast,Fin.val_zero] at vv'
    rw [← Nat.mod_mod_of_dvd _ dp,vv',Nat.zero_mod]
  rw [Nat.add_mod] at eq
  have x := Nat.mod_lt a.val hp
  have y := Nat.mod_lt (-a).val hp
  have nz : a.val%p ≠ 0 := fun h => ha (Nat.dvd_of_mod_eq_zero h)
  by_cases lt : a.val%p+(-a).val%p < p
  · rw [Nat.mod_eq_of_lt lt] at eq;omega
  · rw [Nat.mod_eq_sub_mod (by omega : a.val%p+(-a).val%p ≥ p),
       Nat.mod_eq_of_lt (by omega)] at eq
    omega

omit [NeZero n] in
theorem oddPrime (odd : n%2=1) (dp : p ∣ n) : p%2=1 := by
  by_cases e : p%2=0
  · have nn := Nat.mod_eq_zero_of_dvd (Nat.dvd_trans (Nat.dvd_of_mod_eq_zero e) dp)
    omega
  · omega

def NormalScale (p : Nat) (a : Fin n) := 0 < a.val%p ∧ a.val%p ≤ p/2

theorem normalUnit (pr : Prime p) (hn : n=p^(k+1)) (h : NormalScale p a) :
    ∃ b : Fin n, a*b=1 :=
  (unitChar pr hn a).mpr (fun hd => Nat.ne_of_gt h.1 (Nat.mod_eq_zero_of_dvd hd))

theorem normalizeScale (odd : n%2=1) (pr : Prime p) (dp : p ∣ n) (ha : ¬ p ∣ a.val) :
    NormalScale p a ∨ NormalScale p (-a) := by
  unfold NormalScale
  have ho := oddPrime odd dp
  have nz : a.val%p ≠ 0 := fun h => ha (Nat.dvd_of_mod_eq_zero h)
  have hp := Nat.mod_lt a.val (Nat.lt_trans Nat.zero_lt_one pr.gt)
  rw [scaleSign pr dp ha]
  omega

abbrev Scale (p s : Nat) := Fin (p/2) × Fin (p^s)
abbrev Direction (p d : Nat) := Fin (p^(d+1)) ⊕ Fin (p^d)
abbrev Grid (p s d : Nat) := Scale p s × Direction p d

def scaleNat (c : Scale p s) : Nat := c.1.val+1+p*c.2.val
def scaleFin (c : Scale p s) : Fin n := ↑(scaleNat c)
theorem scaleBound (c : Scale p s) : scaleNat c < p^(s+1) := by
  have ci := c.1.isLt
  have cp : c.1.val+1<p := by omega
  have le := Nat.mul_le_mul_left p (Nat.succ_le_of_lt c.2.isLt)
  rw [Nat.mul_succ] at le
  rw [scaleNat,Nat.pow_succ,Nat.mul_comm (p^s)]
  omega

theorem scaleNormal (dp : p ∣ n) (c : Scale p s) :
    NormalScale p (scaleFin c : Fin n) := by
  have ci := c.1.isLt
  unfold NormalScale scaleFin scaleNat
  rw [Fin.val_natCast,Nat.mod_mod_of_dvd _ dp,Nat.add_mul_mod_self_left,
      Nat.mod_eq_of_lt (by omega : c.1.val+1 < p)]
  omega

theorem scaleMap (pr : Prime p) (ds : p^(s+1) ∣ n) (ha : NormalScale p a) :
    ∃ c : Scale p s, p^(s+1) ∣ ((scaleFin c : Fin n)-a).val := by
  let z := a.val%p^(s+1)
  have hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  have hz : z<p^(s+1) := Nat.mod_lt _ (Nat.pow_pos hp)
  have hl : z%p=a.val%p := by
    unfold z
    rw [Nat.pow_succ,Nat.mod_mul_left_mod]
  obtain ⟨l,r⟩ := ha
  have h' : z/p<p^s := (Nat.div_lt_iff_lt_mul hp).mpr (by rw [←Nat.pow_succ];exact hz)
  let c : Scale p s := (⟨z%p-1,by omega⟩,⟨z/p,h'⟩)
  have eq : scaleNat c=z := by
    change z%p-1+1+p*(z/p)=z
    rw [Nat.sub_add_cancel (by omega),Nat.mod_add_div]
  exact ⟨c,(reduceMod ds _ _).mpr (by rw [scaleFin,reduceCast ds (scaleBound c),eq])⟩

theorem scaleInject (pr : Prime p) (ds : p^(s+1) ∣ n) {c e : Scale p s}
    (he : p^(s+1) ∣ ((scaleFin c : Fin n)-scaleFin e).val) : c=e := by
  have hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  have h := (reduceMod ds _ _).mp he
  rw [scaleFin,scaleFin,reduceCast ds (scaleBound c),reduceCast ds (scaleBound e)] at h
  unfold scaleNat at h
  have hi := c.1.isLt
  have hj := e.1.isLt
  have eq := congrArg (fun z : Nat => z%p) h
  simp only [Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt (show c.1.val+1<p by omega),
    Nat.mod_eq_of_lt (show e.1.val+1<p by omega)] at eq
  have hmul : p*c.2.val=p*e.2.val := by omega
  exact Prod.ext (Fin.ext (by omega)) (Fin.ext (Nat.mul_left_cancel hp hmul))

theorem scaleSquare (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1))
    (ds : p^(s+1) ∣ n) {c e : Scale p s}
    (he : p^(s+1) ∣ ((scaleFin c : Fin n)*scaleFin c-scaleFin e*scaleFin e).val) : c=e := by
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  let a : Fin n := scaleFin c
  let b : Fin n := scaleFin e
  have ha : NormalScale p a := scaleNormal dp _
  have hb : NormalScale p b := scaleNormal dp _
  have ho := oddPrime odd dp
  have ne : a.val%p ≠ (-b).val%p := by
    rw [scaleSign pr dp ((unitChar pr hn _).mp (normalUnit pr hn hb))]
    unfold NormalScale at *
    omega
  have h1 : ¬p ∣ (a- -b).val := fun h => ne ((reduceMod dp _ _).mp h)
  apply scaleInject pr ds
  change p^(s+1) ∣ (a-b).val
  apply pr.remove _ _ _ h1
  rw [←dvdCast ds,Semiring.natCast_mul,castVal,castVal,
    show (a- -b)*(a-b) = a*a-b*b by grind]
  exact he
end ABC168
namespace ABC168
open Fin.NatCast
open Lean.Grind
variable {n p s d k : Nat} [NeZero n] {Y : Type}
variable {x y u v t a b : Fin n} {f : Point n → Y}

def chart : Grid p s d → Fin n × Fin n
  | (c,.inl j) => (scaleFin c,scaleFin c * ↑j.val)
  | (c,.inr j) => (scaleFin c * ↑(p*j.val),scaleFin c)

theorem chartReach (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1)) (z : Grid p s d) :
    @Reach n _ (chart z).1 (chart z).2 := by
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  apply Primitive.reached odd
  rcases z with ⟨c,j|j⟩
  · exact .inl (normalUnit pr hn (scaleNormal dp c))
  · exact .inr (normalUnit pr hn (scaleNormal dp c))

theorem TripleLine.flip (h : TripleLine p s d x y u v) (dd : p^d ∣ n) :
    TripleLine p s d y x v u := by
  obtain ⟨i,j,l,m⟩ := h
  rw [show u*v=v*u by grind,show x*y=y*x by grind] at l
  have w := negMul dd m
  rw [show -(x*v-y*u)=y*u-x*v by grind] at w
  exact ⟨j,i,l,w⟩

theorem leftChartInject (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1))
    (ds : p^(s+1) ∣ n) (dd : p^(d+1) ∣ n) {c e : Scale p s} {i j : Nat}
    (hi : i<p^(d+1)) (hj : j<p^(d+1))
    (h : @TripleLine n p (s+1) (d+1)
      (scaleFin c) (scaleFin c * (i:Fin n)) (scaleFin e) (scaleFin e * (j:Fin n))) :
    c=e ∧ i=j := by
  obtain ⟨x,_,_,det⟩ := h
  have he := scaleSquare odd pr hn ds x
  subst e
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  obtain ⟨b,hb⟩ := normalUnit pr hn (scaleNormal dp c)
  obtain ⟨v,hv⟩ := (idealChar dd _).mp det
  have h' : p^(d+1) ∣ ((j:Fin n)-(i:Fin n)).val :=
    (idealChar dd _).mpr ⟨v*b*b,by grind⟩
  rw [reduceMod dd,reduceCast dd hi,reduceCast dd hj] at h'
  exact ⟨rfl,h'.symm⟩

theorem chartDisjoint (pr : Prime p) (hn : n=p^(k+1)) (_ds : p^(s+1) ∣ n)
    (c e : Scale p s) (i : Nat) :
    ¬p^(s+1) ∣ ((scaleFin e : Fin n)*(↑(p*i):Fin n)*(scaleFin e*(↑(p*i):Fin n))-scaleFin c*scaleFin c).val := by
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  obtain ⟨b,hb⟩ := normalUnit pr hn (scaleNormal dp c)
  intro h
  have v : p ∣ p^(s+1) := by rw [Nat.pow_succ];exact Nat.dvd_mul_left _ _
  obtain ⟨j,hj⟩ := (idealChar dp _).mp (Nat.dvd_trans v h)
  rw [Semiring.natCast_mul] at hj
  apply ((unitChar pr hn _).mp ⟨b,hb⟩)
  exact (idealChar dp _).mpr ⟨b*((scaleFin e : Fin n)*scaleFin e*(p:Fin n)*(i:Fin n)*(i:Fin n)-j),by grind⟩

theorem chartInject (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1))
    (ds : p^(s+1) ∣ n) (dd : p^(d+1) ∣ n) (z w : Grid p s d)
    (h : @TripleLine n p (s+1) (d+1) (chart z).1 (chart z).2 (chart w).1 (chart w).2) :
    z=w := by
  have hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  rcases z with ⟨c,i|i⟩ <;> rcases w with ⟨e,j|j⟩
  · obtain ⟨cc,jj⟩ := leftChartInject (c:=c) (e:=e) odd pr hn ds dd i.isLt j.isLt h
    rw [cc,Fin.ext jj]
  · exact False.elim (chartDisjoint pr hn ds c e j.val h.1)
  · exact False.elim (chartDisjoint pr hn ds e c i.val (h.symm ds dd).1)
  · have bound (w : Fin (p^d)) : p*w.val<p^(d+1) := by
      rw [Nat.pow_succ,Nat.mul_comm (p^d)]
      exact Nat.mul_lt_mul_of_pos_left w.isLt hp
    obtain ⟨cc,jj⟩ := leftChartInject (c:=c) (e:=e) odd pr hn ds dd (bound i) (bound j) (h.flip dd)
    rw [cc,Fin.ext (Nat.mul_left_cancel hp jj)]

theorem slopeRead (ds : p^(s+1) ∣ n) (dd : p^(d+1) ∣ n) (sd : s ≤ d)
    (ha : p^(s+1) ∣ (a-x).val) (hb : p^(d+1) ∣ (x*b-y).val) :
    TripleLine p (s+1) (d+1) x y a (a*b) := by
  have le := Nat.pow_dvd_pow p (Nat.succ_le_succ sd)
  obtain ⟨i,hi⟩ := (idealChar ds _).mp ha
  obtain ⟨j,hj⟩ := (idealChar dd _).mp hb
  obtain ⟨l,hl⟩ := (idealChar ds _).mp (Nat.dvd_trans le hb)
  have eq : a*b-y=(↑(p^(s+1)):Fin n)*(i*b+l) := by grind
  exact ⟨(idealChar ds _).mpr ⟨i*(a+x),by grind⟩,
    (idealChar ds _).mpr ⟨(i*b+l)*(a*b+y),by grind⟩,
    (idealChar ds _).mpr ⟨i*(a*b)+x*(i*b+l),by grind⟩,
    (idealChar dd _).mpr ⟨a*j,by grind⟩⟩

theorem slopeIndex (pr : Prime p) (dd : p^(d+1) ∣ n) (x y : Fin n)
    (hx : ∃ b : Fin n, x*b=1) :
    ∃ j : Fin (p^(d+1)), p^(d+1) ∣ (x*(↑j.val)-y).val ∧ (p ∣ y.val → p ∣ j.val) := by
  obtain ⟨b,hb⟩ := hx
  have hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  let j : Fin (p^(d+1)) := ⟨(b*y).val%p^(d+1),Nat.mod_lt _ (Nat.pow_pos hp)⟩
  have eq : p^(d+1) ∣ ((↑j.val : Fin n)-b*y).val := by
    rw [reduceMod dd,reduceCast dd j.isLt]
  obtain ⟨i,hi⟩ := (idealChar dd _).mp eq
  refine ⟨j,(idealChar dd _).mpr ⟨x*i,by grind⟩,?_⟩
  intro h
  have dp : p ∣ p^(d+1) := by rw [Nat.pow_succ];exact Nat.dvd_mul_left _ _
  have pp := Nat.dvd_trans dp dd
  obtain ⟨l,hl⟩ := (idealChar pp _).mp h
  obtain ⟨m,hm⟩ := (idealChar pp _).mp (Nat.dvd_trans dp eq)
  exact (dvdCast pp).mp ((idealChar pp _).mpr ⟨m+b*l,by grind⟩)

theorem negRead (ds : p^s ∣ n) (dd : p^d ∣ n) (x y : Fin n) :
    TripleLine p s d x y (-x) (-y) := by
  exact ⟨(idealChar ds _).mpr ⟨0,by grind⟩,(idealChar ds _).mpr ⟨0,by grind⟩,
    (idealChar ds _).mpr ⟨0,by grind⟩,(idealChar dd _).mpr ⟨0,by grind⟩⟩

theorem chartSurject (odd : n%2=1) (pr : Prime p) (hn : n=p^(k+1))
    (ds : p^(s+1) ∣ n) (dd : p^(d+1) ∣ n) (sd : s ≤ d)
    (h : Reach x y) :
    ∃ z : Grid p s d, TripleLine p (s+1) (d+1) x y (chart z).1 (chart z).2 := by
  have dp : p ∣ n := by rw [hn,Nat.pow_succ];exact Nat.dvd_mul_left _ _
  have hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  have left {x y : Fin n} (hx : NormalScale p x) :
      ∃ z : Grid p s d, TripleLine p (s+1) (d+1) x y (chart z).1 (chart z).2 := by
    obtain ⟨c,hc⟩ := scaleMap pr ds hx
    obtain ⟨j,hj,_⟩ := slopeIndex pr dd x y (normalUnit pr hn hx)
    exact ⟨(c,.inl j),slopeRead ds dd sd hc hj⟩
  have right {x y : Fin n} (hy : NormalScale p y) (hx : p ∣ x.val) :
      ∃ z : Grid p s d, TripleLine p (s+1) (d+1) x y (chart z).1 (chart z).2 := by
    obtain ⟨c,hc⟩ := scaleMap pr ds hy
    obtain ⟨j,hj,hm⟩ := slopeIndex pr dd y x (normalUnit pr hn hy)
    obtain ⟨i,hi⟩ := hm hx
    have lt : i<p^d := by
      have h' := j.isLt
      rw [hi,Nat.pow_succ,Nat.mul_comm (p^d)] at h'
      exact Nat.lt_of_mul_lt_mul_left h'
    rw [hi] at hj
    exact ⟨(c,.inr ⟨i,lt⟩),(slopeRead ds dd sd hc hj).flip dd⟩
  have neg (u v : Fin n) (hu : TripleLine p (s+1) (d+1) (-x) (-y) u v) :
      TripleLine p (s+1) (d+1) x y u v :=
    (negRead ds dd _ _).trans hu ds dd ((h.neg odd).primitive pr hn)
  by_cases div : p ∣ x.val
  · have nd : ¬p ∣ y.val := fun hy => (reach_iff odd pr hn).mp h ⟨div,hy⟩
    rcases normalizeScale odd pr dp nd with r|r
    · exact right r div
    · obtain ⟨z,hz⟩ := right r (negMul dp div)
      exact ⟨z,neg _ _ hz⟩
  · rcases normalizeScale odd pr dp div with r|r
    · exact left r
    · obtain ⟨z,hz⟩ := left (y:= -y) r
      exact ⟨z,neg _ _ hz⟩

/-- Enumeration of precisely the attained labels by the finite Cartesian grid. -/
theorem gridCount (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (sd : s ≤ d) (hi : d+1 ≤ k+1) (R : Reads p (s+1) (d+1) t f) :
    ∃ g : Grid p s d → Y,
      (∀ i j, g i=g j → i=j) ∧ (∀ a, Visit a → ∃ i, g i=f a) ∧
      (∀ i, ∃ a, Visit a ∧ g i=f a) := by
  have dd : p^(d+1) ∣ n := by rw [hn]; exact Nat.pow_dvd_pow _ hi
  have ds := Nat.dvd_trans (Nat.pow_dvd_pow p (Nat.succ_le_succ sd)) dd
  refine ⟨fun z => f (F t (chart z).1 (chart z).2),?_,?_,?_⟩
  · intro i j h
    have r := (R _ _ _ _ (chartReach odd pr hn i) (chartReach odd pr hn j)).mp h.symm
    exact chartInject odd pr hn ds dd i j ((fReading ds ht).mpr r)
  · intro a ha
    obtain ⟨x,y,hx,rfl⟩ := ha.lift ht
    obtain ⟨z,hz⟩ := chartSurject odd pr hn ds dd sd hx
    exact ⟨z,(R _ _ _ _ hx (chartReach odd pr hn z)).mpr ((fReading ds ht).mp hz)⟩
  · intro i
    exact ⟨_,(chartReach odd pr hn i).visit ht,rfl⟩

#print axioms gridCount
end ABC168
namespace ABC168

/-- A finite enumeration without repetition. -/
structure Numbering (n : Nat) (X : Type) where
  atIndex : Fin n → X
  inj : ∀ i j, atIndex i = atIndex j → i=j
  onto : ∀ z, ∃ i, atIndex i=z

variable {m l n p s d k : Nat} {X Y : Type}

def Numbering.single (n : Nat) : Numbering n (Fin n) :=
  ⟨id,fun _ _ h => h, fun x => ⟨x,rfl⟩⟩

def Numbering.pair (f : Numbering m X) (g : Numbering l Y) (hl : 0<l) :
    Numbering (m*l) (X × Y) where
  atIndex z := (f.atIndex ⟨z.val/l,(Nat.div_lt_iff_lt_mul hl).mpr z.isLt⟩,
                g.atIndex ⟨z.val%l,Nat.mod_lt _ hl⟩)
  inj i j h := by
    obtain ⟨a,b⟩ := Prod.mk.inj h
    have h1 : i.val/l=j.val/l := congrArg Fin.val (f.inj _ _ a)
    have h2 : i.val%l=j.val%l := congrArg Fin.val (g.inj _ _ b)
    apply Fin.ext
    exact (Nat.div_add_mod' i.val l).symm.trans (by rw [h1,h2,Nat.div_add_mod'])
  onto := by
    rintro ⟨x,y⟩
    obtain ⟨i,rfl⟩ := f.onto x
    obtain ⟨j,rfl⟩ := g.onto y
    have lt : j.val+l*i.val < m*l := by
      have h := Nat.mul_le_mul_left l (Nat.succ_le_of_lt i.isLt)
      rw [Nat.mul_succ,Nat.mul_comm l m] at h
      have hj := j.isLt
      omega
    refine ⟨⟨_,lt⟩, Prod.ext (congrArg f.atIndex (Fin.ext ?_)) (congrArg g.atIndex (Fin.ext ?_))⟩
    · change (j.val+l*i.val)/l=i.val
      rw [Nat.add_mul_div_left _ _ hl,Nat.div_eq_of_lt j.isLt,Nat.zero_add]
    · change (j.val+l*i.val)%l=j.val
      rw [Nat.add_mul_mod_self_left,Nat.mod_eq_of_lt j.isLt]

def Numbering.sumFin (m l : Nat) : Numbering (m+l) (Fin m ⊕ Fin l) where
  atIndex z := if h : z.val<m then .inl ⟨_,h⟩ else .inr ⟨z.val-m,by omega⟩
  inj i j h := by
    apply Fin.ext
    split at h <;> split at h
    · have H := congrArg Fin.val (Sum.inl.inj h)
      exact H
    · contradiction
    · contradiction
    · have he : i.val-m=j.val-m := congrArg Fin.val (Sum.inr.inj h)
      omega
  onto := by
    rintro (i | j)
    · refine ⟨⟨i.val,by omega⟩,?_⟩
      simp only
      split
      · rfl
      · omega
    · refine ⟨⟨m+j.val,by omega⟩,?_⟩
      simp only
      split
      · omega
      · apply congrArg Sum.inr
        apply Fin.ext
        change m+j.val-m=j.val
        omega

/-- s and d here are one less than the two readout depths. -/
def labelCount (p s d : Nat) := (p/2*p^s)*(p^(d+1)+p^d)

def numberGrid (s d : Nat) (pr : Prime p) : Numbering (labelCount p s d) (Grid p s d) :=
  let hp := Nat.lt_trans Nat.zero_lt_one pr.gt
  ((Numbering.single (p/2)).pair (Numbering.single (p^s)) (Nat.pow_pos hp)).pair
    (Numbering.sumFin (p^(d+1)) (p^d)) (Nat.add_pos_left (Nat.pow_pos hp) _)

variable [NeZero n] {t : Fin n} {f : Point n → Y}

def Count (f : Point n → Y) (m : Nat) : Prop :=
  ∃ g : Fin m → Y, (∀ i j, g i=g j → i=j) ∧ (∀ a, Visit a → ∃ i, g i=f a) ∧
    (∀ i, ∃ a, Visit a ∧ g i=f a)

theorem countABC (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    (sd : s ≤ d) (hi : d+1 ≤ k+1) (R : Reads p (s+1) (d+1) t f) :
    Count f (labelCount p s d) := by
  obtain ⟨g,inj,onto,back⟩ := gridCount odd ht pr hn sd hi R
  let e := numberGrid s d pr
  refine ⟨fun i => g (e.atIndex i),fun i j h => e.inj i j (inj _ _ h),?_,fun i => back _⟩
  intro a ha
  obtain ⟨z,hz⟩ := onto _ ha
  obtain ⟨i,rfl⟩ := e.onto z
  exact ⟨i,hz⟩

theorem prime7 : Prime 7 := by
  refine ⟨by decide,fun a b h => ?_⟩
  have field : ∀ i j : Fin 7, (i.val*j.val)%7=0 → i.val=0 ∨ j.val=0 := by decide
  rw [Nat.dvd_iff_mod_eq_zero,Nat.mul_mod] at h
  rw [Nat.dvd_iff_mod_eq_zero,Nat.dvd_iff_mod_eq_zero]
  exact field ⟨a%7,Nat.mod_lt _ (by decide)⟩ ⟨b%7,Nat.mod_lt _ (by decide)⟩ h

theorem counts49 :
    Count (cell 7 1 1 (25:Fin 49)) 24 ∧
    Count (cell 7 1 2 (25:Fin 49)) 168 ∧
    Count (cell 7 2 2 (25:Fin 49)) 1176 := by
  have h (s d : Nat) (sd : s≤d) (hi : d+1≤1+1) :
      Count (cell 7 (s+1) (d+1) (25:Fin 49)) (labelCount 7 s d) :=
    countABC (k:=1) (by decide) (t:=(25:Fin 49)) (by decide) prime7 (by decide) sd hi
      (realizes (by decide) prime7 (by decide) (Nat.succ_le_succ sd) hi)
  exact ⟨h 0 0 (by decide) (by decide),h 0 1 (by decide) (by decide),h 1 1 (by decide) (by decide)⟩

#print axioms countABC
#print axioms counts49
end ABC168

namespace ABC168
variable {n p k : Nat} [NeZero n] {t : Fin n} {Y : Type}

/-- Every compatible readout on visited triples has one and only one
    resolution, and exactly the indicated number of attained labels.
    The arguments s,d to labelCount are the numbers of extra digits. -/
theorem completeABC (odd : n%2=1) (ht : t*2=1) (pr : Prime p) (hn : n=p^(k+1))
    {f : Point n → Y} (cf : Compatible p f) :
    ∃ s d : Nat, s ≤ d ∧ d ≤ k ∧ Reads p (s+1) (d+1) t f ∧ Count f (labelCount p s d) ∧
      ∀ i j : Nat, 1 ≤ i → i ≤ j → j ≤ k+1 → Reads p i j t f → (s+1=i ∧ d+1=j) := by
  obtain ⟨s,d,lo,sd,hi,R⟩ := (iffABC odd ht pr hn f).mp cf
  cases s with
  | zero => omega
  | succ s =>
    cases d with
    | zero => omega
    | succ d =>
      exact ⟨s,d,by omega,by omega,R,countABC odd ht pr hn (by omega) hi R,
        fun _ _ h1 h2 h3 G => uniqueABC odd ht pr hn lo sd hi h1 h2 h3 R G⟩

theorem only49 {f : Point 49 → Y} (cf : Compatible 7 f) :
    (Reads 7 1 1 25 f ∧ Count f 24) ∨
    (Reads 7 1 2 25 f ∧ Count f 168) ∨
    (Reads 7 2 2 25 f ∧ Count f 1176) := by
  obtain ⟨s,d,sd,hi,R,C,_⟩ := completeABC (k:=1) (t:=(25:Fin 49))
    (by decide) (by decide) prime7 (by decide) cf
  have choices : (s=0 ∧ d=0) ∨ (s=0 ∧ d=1) ∨ (s=1 ∧ d=1) := by omega
  rcases choices with ⟨rfl,rfl⟩|⟨rfl,rfl⟩|⟨rfl,rfl⟩
  · exact .inl ⟨R,C⟩
  · exact .inr (.inl ⟨R,C⟩)
  · exact .inr (.inr ⟨R,C⟩)

#print axioms completeABC
#print axioms only49
end ABC168
