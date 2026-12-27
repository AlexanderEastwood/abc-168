import LocalSite
import Addition
import CountCRT
import FactorInduction
import QuotientBridge
/-!
The bridge from the arithmetic moduli to products of paired sites.
The empty product corresponds to the single primitive pair modulo one.
-/
noncomputable section
namespace FareyProfile
open FareyMoment FareyMoment.Digits FareyMoment.Walk PairedSite
open scoped Fin.CommRing

def alpha (n : ℕ) := ∑ p ∈ n.primeFactors, 1 / (p:ℝ)
def beta (n : ℕ) := ∑ p ∈ n.primeFactors, (1 / (p:ℝ))^2
def rates (S : List PairedSite) := (S.map PairedSite.site).map Site.r

structure Identifies (n : ℕ) [NeZero n] (S : List PairedSite) where
  E : Primitive n ≃ (group S).X
  flip : ∀ x, E (primitiveNeg x) = globalSign S (E x)
  stat : ∀ x, (group S).μ (E x) = 1 / (Fintype.card (Primitive n) : ℝ)
  word : ∀ x, (group S).oriented true (E x) = (localCount x : ℝ) / (n:ℝ)^3
  mean : (rates S).sum = alpha n
  err : sq (rates S) = beta n
  ne : 2 < n → S ≠ []

def unitModel : Identifies 1 [] := by
  let z : Primitive 1 := wordColumn ![0,0,0]
  have one (x : Primitive 1) : x = z := Subtype.ext (Subsingleton.elim _ _)
  letI : Unique (Primitive 1) := ⟨⟨z⟩,one⟩
  let e : Primitive 1 ≃ Unit := ⟨fun _ => (),fun _ => z,fun x => (one x).symm,fun _ => rfl⟩
  refine ⟨e,fun _ => rfl,?_,?_,?_,?_,by simp⟩
  · intro x
    change (1:ℝ) = 1 / (Fintype.card (Primitive 1) : ℝ)
    simp
  · intro x
    have hc := localCount_sum 1
    rw [Fintype.sum_unique] at hc
    change localCount z = _ at hc
    change (1:ℝ)*1 = _
    norm_num [one x,hc]
  · simp [rates,alpha]
  · simp [rates,beta,sq]

def Model (n : ℕ) := ∀ [NeZero n], ∃ S : List PairedSite, Nonempty (Identifies n S)

variable {p e m : ℕ} [NeZero p] [NeZero m] {S : List PairedSite}

private theorem negCRT (c : Nat.Coprime (p^e) m) (x : Primitive (p^e*m)) :
    primitiveCRT c (primitiveNeg x) =
      (primitiveNeg (primitiveCRT c x).1,primitiveNeg (primitiveCRT c x).2) := by
  have eq := primitiveCRT_val c (primitiveNeg x)
  change _ = pairCRT c (-x.val) at eq
  rw [pairCRT_neg,← primitiveCRT_val] at eq
  exact Prod.ext (Subtype.ext (congrArg Prod.fst eq)) (Subtype.ext (congrArg Prod.snd eq))

def extendModel (hp : p.Prime) (ho : 2 < p) (he : 0 < e) (hm : 0 < m)
    (c : Nat.Coprime (p^e) m) (t : Identifies m S) :
    Identifies (p^e*m) (pairedSite hp he ho :: S) := by
  let E : Primitive (p^e*m) ≃ (group (pairedSite hp he ho::S)).X :=
    (primitiveCRT c).trans (Equiv.prodCongr (Equiv.refl _) t.E)
  refine ⟨E,?_,?_,?_,?_,?_,fun _ => List.cons_ne_nil _ _⟩
  · intro x
    change ((primitiveCRT c (primitiveNeg x)).1,t.E (primitiveCRT c (primitiveNeg x)).2) =
      (primitiveNeg (primitiveCRT c x).1,globalSign S (t.E (primitiveCRT c x).2))
    rw [negCRT]
    exact Prod.ext rfl (t.flip _)
  · intro x
    change (1 / (Fintype.card (Primitive (p^e)):ℝ)) *
      (group S).μ (t.E (primitiveCRT c x).2) = _
    rw [t.stat,Fintype.card_congr (primitiveCRT c),Fintype.card_prod,Nat.cast_mul]
    ring
  · intro x
    let a := (primitiveCRT c x).1
    let y := (primitiveCRT c x).2
    change (product ((site hp he ho)::S.map PairedSite.site)).oriented true (a,t.E y) = _
    erw [product_oriented (site hp he ho) (S.map PairedSite.site) true a (t.E y),site_probability hp he ho true a]
    change ((localCount a : ℝ)/((p^e:ℕ):ℝ)^3) * (group S).oriented true (t.E y) = _
    have e1 : localCount x = localCount a * localCount y := orientedCRT c x
    rw [t.word,e1,Nat.cast_mul,Nat.cast_mul,mul_pow,div_mul_div_comm]
  · change 1 / (p:ℝ) + (rates S).sum = _
    rw [t.mean,alpha,alpha,prime_sum hp he hm c]
  · change (1 / (p:ℝ))^2 + sq (rates S) = _
    rw [t.err,beta,beta,prime_sum hp he hm c]

theorem all_models (n : ℕ) (hn : 0 < n) (ho : Odd n) : Model n := by
  refine odd_induction (P:=Model) ?_ ?_ n hn ho
  · intro _
    exact ⟨[],⟨unitModel⟩⟩
  · intro p e m hp ho he hm _ hc ih _
    let : NeZero p := ⟨hp.ne_zero⟩
    let : NeZero m := ⟨hm.ne'⟩
    obtain ⟨S,⟨t⟩⟩ := ih
    exact ⟨_,⟨extendModel hp ho he hm hc t⟩⟩

theorem odd_farey_three {n : ℕ} [NeZero n] (hn : 2 < n) (ho : Odd n) :
    |tv (fun y => (step n ^ 3) (base n) y) (fun _ => 1/(Fintype.card (Vertex n):ℝ)) -
      phi (alpha n)| ≤ 7 * beta n := by
  have hm : Model n := all_models n (by omega) ho
  obtain ⟨S,⟨t⟩⟩ := @hm ‹NeZero n›
  have hflip (x : Primitive n) : (t.E.symm (globalSign S (t.E x))).val = -x.val := by
    rw [← t.flip,Equiv.symm_apply_apply]
    rfl
  have u := transferred hn S (t.ne hn) t.E hflip t.stat t.word
  have good : Good (rates S) := (group S).good
  rw [← t.mean, ← t.err, ← profile_eq_phi good]
  exact u

theorem odd_digit_three {n : ℕ} [NeZero n] (hn : 2 < n) (ho : Odd n) :
    |tv (fun y => ((Finset.univ.filter (fun w : Fin 3 → Fin n =>
          endpoint (initial n) w = y)).card : ℝ) / (Fintype.card (Fin 3 → Fin n) : ℝ))
      (fun _ => 1/(Fintype.card (Vertex n):ℝ)) - phi (alpha n)| ≤ 7 * beta n := by
  simp_rw [probability_eq_walk hn]
  exact odd_farey_three hn ho
end FareyProfile
#print axioms FareyProfile.all_models
#print axioms FareyProfile.odd_farey_three
#print axioms FareyProfile.odd_digit_three
