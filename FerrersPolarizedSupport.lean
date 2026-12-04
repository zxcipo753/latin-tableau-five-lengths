import Std

namespace FerrersPolarizedSupport

def clipped (q : Nat) (xs : List Nat) : Nat :=
  (xs.map (fun n => min q n)).sum

theorem clipped_le_sum (q : Nat) (xs : List Nat) : clipped q xs ≤ xs.sum := by
  induction xs with
  | nil => simp [clipped]
  | cons a xs ih =>
    simp only [clipped, List.map_cons, List.sum_cons] at ih ⊢
    exact Nat.add_le_add (Nat.min_le_right q a) ih

theorem clipped_le_length (q : Nat) (xs : List Nat) :
    clipped q xs ≤ xs.length * q := by
  induction xs with
  | nil => simp [clipped]
  | cons a xs ih =>
    simp only [clipped, List.map_cons, List.sum_cons, List.length_cons, Nat.add_mul,
      Nat.one_mul] at ih ⊢
    have ha := Nat.min_le_left q a
    omega

theorem clipped_of_small (q : Nat) (xs : List Nat) (h : ∀ a ∈ xs, a ≤ q) :
    clipped q xs = xs.sum := by
  induction xs with
  | nil => simp [clipped]
  | cons a xs ih =>
    have ha := h a (List.mem_cons_self ..)
    have ht : ∀ x ∈ xs, x ≤ q := fun x hx => h x (List.mem_cons_of_mem a hx)
    simpa [clipped, Nat.min_eq_right ha] using congrArg (a + ·) (ih ht)

theorem clipped_of_large (q : Nat) (xs : List Nat) (h : ∀ a ∈ xs, q ≤ a) :
    clipped q xs = xs.length*q := by
  induction xs with
  | nil => simp [clipped]
  | cons a xs ih =>
    have ha := h a (List.mem_cons_self ..)
    have ht : ∀ x ∈ xs, q ≤ x := fun x hx => h x (List.mem_cons_of_mem a hx)
    simpa [clipped, Nat.min_eq_left ha, Nat.add_mul, Nat.add_comm] using congrArg (q + ·) (ih ht)

/-- Split at the last budget at most q. The selected costs can be out of order. -/
theorem cumulative_clip (q : Nat) (early late small large : List Nat)
    (prefix_cost : early.sum ≤ small.sum) (same_tail : late.length = large.length)
    (hs : ∀ a ∈ small, a ≤ q) (hl : ∀ a ∈ large, q ≤ a) :
    clipped q (early ++ late) ≤ clipped q (small ++ large) := by
  have split (a b : List Nat) : clipped q (a ++ b) = clipped q a + clipped q b := by
    simp [clipped]
  rw [split, split, clipped_of_small q small hs, clipped_of_large q large hl, ← same_tail]
  exact Nat.add_le_add (Nat.le_trans (clipped_le_sum q early) prefix_cost)
    (clipped_le_length q late)

/-- Reassemble a quadratic form after checking its diagonal terms and the sums
of the two orientations of its mixed terms. -/
theorem mixed_term (a b one two budget : Nat) (h : one + two ≤ budget) :
    a*b*one + b*a*two ≤ a*b*budget := by
  rw [Nat.mul_comm b a, ← Nat.mul_add]
  exact Nat.mul_le_mul_left (a*b) h

/-- The area polynomial after pairing the two orientations of each mixed term. -/
def polarized {ι : Type} (f : ι → ι → Nat) : List (ι × Nat) → Nat
  | [] => 0
  | (i,a) :: xs => a*a*f i i +
      (xs.map (fun (j,b) => a*b*(f i j + f j i))).sum + polarized f xs

private theorem mixed_sum_le {ι : Type} (f g : ι → ι → Nat) (i : ι) (a : Nat)
    (xs : List (ι × Nat)) (mixed : ∀ j, f i j + f j i ≤ g i j + g j i) :
    (xs.map (fun (j,b) => a*b*(f i j + f j i))).sum ≤
      (xs.map (fun (j,b) => a*b*(g i j + g j i))).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rcases x with ⟨j,b⟩
    exact Nat.add_le_add (Nat.mul_le_mul_left (a*b) (mixed j)) ih

theorem polarized_le {ι : Type} (f g : ι → ι → Nat)
    (diag : ∀ i, f i i ≤ g i i)
    (mixed : ∀ i j, f i j + f j i ≤ g i j + g j i)
    (xs : List (ι × Nat)) : polarized f xs ≤ polarized g xs := by
  induction xs with
  | nil => simp [polarized]
  | cons x xs ih =>
    rcases x with ⟨i,a⟩
    exact Nat.add_le_add (Nat.add_le_add (Nat.mul_le_mul_left (a*a) (diag i))
      (mixed_sum_le f g i a xs (mixed i))) ih

def priceSum (f : Nat → Int) (sizes : List Nat) : Int :=
  (sizes.map f).sum

private theorem priceSum_mono (f g : Nat → Int) (qs : List Nat)
    (h : ∀ q ∈ qs, f q ≤ g q) : priceSum f qs ≤ priceSum g qs := by
  induction qs with
  | nil => simp [priceSum]
  | cons q qs ih =>
    change f q + priceSum f qs ≤ g q + priceSum g qs
    exact Int.add_le_add (h q (List.mem_cons_self ..))
      (ih (fun x hx => h x (List.mem_cons_of_mem q hx)))

private theorem shift_sum (f : Nat → Int) (shift : Int) (qs : List Nat) :
    priceSum (fun q => f q + shift * (q : Int)) qs =
      priceSum f qs + shift * (qs.sum : Int) := by
  induction qs with
  | nil => simp [priceSum]
  | cons q qs ih =>
    change f q + shift * (q : Int) + priceSum (fun n => f n + shift * (n : Int)) qs =
      f q + priceSum f qs + shift * (((q :: qs).sum : Nat) : Int)
    rw [ih, List.sum_cons, Int.natCast_add, Int.mul_add]
    omega

/-- A signed shift times cardinality sums to the same shift times the diagram area. -/
theorem price_transfer (qs : List Nat) (target source : Nat → Int)
    (shift demand sourceDemand : Int)
    (support : ∀ q ∈ qs, source q + shift * (q : Int) ≤ target q)
    (source_valid : sourceDemand ≤ priceSum source qs)
    (area : demand ≤ sourceDemand + shift * (qs.sum : Int)) :
    demand ≤ priceSum target qs := by
  have bound := priceSum_mono _ _ qs support
  rw [shift_sum] at bound
  exact Int.le_trans area (Int.le_trans (Int.add_le_add_right source_valid _) bound)

end FerrersPolarizedSupport
