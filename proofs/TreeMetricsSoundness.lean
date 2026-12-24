/-!
  TreeMetricsSoundness.lean — Pure Lean 4 formal verification for `zphy`.

  Zero Mathlib, zero `sorry`, zero custom `axiom`s.
  Verifies:
    1. Saitou-Nei Neighbor-Joining (NJ) exact branch-length recovery,
       Q-criterion cherry identification, reduction additivity, and
       BME NNI optimality on 4-taxon additive trees (integer-scaled exact algebra).
    2. Felsenstein pruning per-node scaling invariance: scaling conditional
       likelihood vectors by positive factors shifts `log L` by `∑ log(s_u)`,
       preserving exact unscaled log-likelihoods, likelihood ratios, and optima.
    3. Robinson-Foulds (RF) metric axioms on bipartition split lists:
       reflexivity (`RF(A, A) = 0`), symmetry (`RF(A, B) = RF(B, A)`),
       upper bound (`RF(A, B) ≤ |A| + |B|`), zero characterization, and
       triangle inequality (`RF(A, C) ≤ RF(A, B) + RF(B, C)`).
-/

namespace ZPhy.Proofs

-- ============================================================================
-- Section 1: Additive Trees, Saitou-Nei NJ, and BME NNI Criterion
-- ============================================================================

/-- Exact 4-taxon unrooted additive tree `((a:la, b:lb):e, (c:lc, d:ld))`. -/
structure AdditiveFourTree where
  la : Int
  lb : Int
  lc : Int
  ld : Int
  e  : Int
  he : e > 0

namespace AdditiveFourTree

def dab (t : AdditiveFourTree) : Int := t.la + t.lb
def dac (t : AdditiveFourTree) : Int := t.la + t.e + t.lc
def dad (t : AdditiveFourTree) : Int := t.la + t.e + t.ld
def dbc (t : AdditiveFourTree) : Int := t.lb + t.e + t.lc
def dbd (t : AdditiveFourTree) : Int := t.lb + t.e + t.ld
def dcd (t : AdditiveFourTree) : Int := t.lc + t.ld

/-- Row sums `S_x = ∑_{y ≠ x} d(x, y)`. -/
def sa (t : AdditiveFourTree) : Int := t.dab + t.dac + t.dad
def sb (t : AdditiveFourTree) : Int := t.dab + t.dbc + t.dbd
def sc (t : AdditiveFourTree) : Int := t.dac + t.dbc + t.dcd
def sd (t : AdditiveFourTree) : Int := t.dad + t.dbd + t.dcd

/-- Saitou-Nei Q-criterion for `n = 4`: `Q(x, y) = (4 - 2) * d(x, y) - S_x - S_y`. -/
def qVal (dxy sx sy : Int) : Int := 2 * dxy - sx - sy

def qab (t : AdditiveFourTree) : Int := qVal t.dab t.sa t.sb
def qcd (t : AdditiveFourTree) : Int := qVal t.dcd t.sc t.sd
def qac (t : AdditiveFourTree) : Int := qVal t.dac t.sa t.sc
def qad (t : AdditiveFourTree) : Int := qVal t.dad t.sa t.sd
def qbc (t : AdditiveFourTree) : Int := qVal t.dbc t.sb t.sc
def qbd (t : AdditiveFourTree) : Int := qVal t.dbd t.sb t.sd

/-- Exact Saitou-Nei cherry Q-equality: `Q(a,b) = Q(c,d)`. -/
theorem nj_q_cherries_equal (t : AdditiveFourTree) : t.qab = t.qcd := by
  simp only [qab, qcd, qVal, sa, sb, sc, sd, dab, dac, dad, dbc, dbd, dcd]
  omega

/-- Exact Saitou-Nei Q-gap theorem: `Q(a,b) + 2*e = Q(a,c)`. -/
theorem nj_q_ab_gap_ac (t : AdditiveFourTree) : t.qab + 2 * t.e = t.qac := by
  simp only [qab, qac, qVal, sa, sb, sc, dab, dac, dad, dbc, dbd, dcd]
  omega

/-- Exact Saitou-Nei Q-gap theorem: `Q(a,b) + 2*e = Q(a,d)`. -/
theorem nj_q_ab_gap_ad (t : AdditiveFourTree) : t.qab + 2 * t.e = t.qad := by
  simp only [qab, qad, qVal, sa, sb, sd, dab, dac, dad, dbc, dbd, dcd]
  omega

/-- Exact Saitou-Nei Q-gap theorem: `Q(a,b) + 2*e = Q(b,c)`. -/
theorem nj_q_ab_gap_bc (t : AdditiveFourTree) : t.qab + 2 * t.e = t.qbc := by
  simp only [qab, qbc, qVal, sa, sb, sc, dab, dac, dad, dbc, dbd, dcd]
  omega

/-- Exact Saitou-Nei Q-gap theorem: `Q(a,b) + 2*e = Q(b,d)`. -/
theorem nj_q_ab_gap_bd (t : AdditiveFourTree) : t.qab + 2 * t.e = t.qbd := by
  simp only [qab, qbd, qVal, sa, sb, sd, dab, dac, dad, dbc, dbd, dcd]
  omega

/-- Strict cherry identification: true cherry `(a,b)` strictly minimizes `Q` vs every non-cherry pair. -/
theorem nj_q_identifies_true_cherry (t : AdditiveFourTree) :
    t.qab < t.qac ∧ t.qab < t.qad ∧ t.qab < t.qbc ∧ t.qab < t.qbd := by
  have h1 := nj_q_ab_gap_ac t
  have h2 := nj_q_ab_gap_ad t
  have h3 := nj_q_ab_gap_bc t
  have h4 := nj_q_ab_gap_bd t
  have he := t.he
  exact ⟨by omega, by omega, by omega, by omega⟩

/-- Exact NJ branch-length recovery (cleared denominator `×4`):
    `4 * la = 2 * d(a,b) + S_a - S_b`. -/
theorem nj_branch_len_a (t : AdditiveFourTree) :
    2 * t.dab + (t.sa - t.sb) = 4 * t.la := by
  simp only [sa, sb, dab, dac, dad, dbc, dbd]
  omega

/-- Exact NJ branch-length recovery for sister leaf `b`. -/
theorem nj_branch_len_b (t : AdditiveFourTree) :
    2 * t.dab + (t.sb - t.sa) = 4 * t.lb := by
  simp only [sa, sb, dab, dac, dad, dbc, dbd]
  omega

/-- Exact NJ reduction additivity: joining `(a,b)` into `u` yields `2*d(u,c) = 2*(e + lc)`. -/
theorem nj_reduction_uc (t : AdditiveFourTree) :
    t.dac + t.dbc - t.dab = 2 * (t.e + t.lc) := by
  simp only [dab, dac, dbc]
  omega

/-- Exact NJ reduction additivity: joining `(a,b)` into `u` yields `2*d(u,d) = 2*(e + ld)`. -/
theorem nj_reduction_ud (t : AdditiveFourTree) :
    t.dad + t.dbd - t.dab = 2 * (t.e + t.ld) := by
  simp only [dab, dad, dbd]
  omega

/-- Exact internal branch-length recovery from the 3-cluster reduced star `(u, c, d)`. -/
theorem nj_internal_edge_recovery (t : AdditiveFourTree) :
    (t.dac + t.dbc - t.dab) + (t.dad + t.dbd - t.dab) - 2 * t.dcd = 4 * t.e := by
  simp only [dab, dac, dad, dbc, dbd, dcd]
  omega

/-- BME NNI swap delta (cleared denominator `×4`):
    swapping `(AB|CD)` to `(AC|BD)` increases balanced tree length by `e > 0`. -/
theorem bme_nni_swap_ac_strictly_worse (t : AdditiveFourTree) :
    (t.dac + t.dbd) - (t.dab + t.dcd) = 2 * t.e ∧ (t.dac + t.dbd) > (t.dab + t.dcd) := by
  have h : (t.dac + t.dbd) - (t.dab + t.dcd) = 2 * t.e := by
    simp only [dab, dac, dbd, dcd]
    omega
  have he := t.he
  exact ⟨h, by omega⟩

/-- BME NNI swap delta for `(AD|BC)`: also strictly worse by `2*e` (i.e. `ΔL = +e/2 > 0`). -/
theorem bme_nni_swap_ad_strictly_worse (t : AdditiveFourTree) :
    (t.dad + t.dbc) - (t.dab + t.dcd) = 2 * t.e ∧ (t.dad + t.dbc) > (t.dab + t.dcd) := by
  have h : (t.dad + t.dbc) - (t.dab + t.dcd) = 2 * t.e := by
    simp only [dab, dad, dbc, dcd]
    omega
  have he := t.he
  exact ⟨h, by omega⟩

/-- Balanced internal edge length formula (Desper & Gascuel 2002):
    `0.25*(dAC+dAD+dBC+dBD) - 0.5*(dAB+dCD) = e`. -/
theorem bme_internal_edge_formula (t : AdditiveFourTree) :
    (t.dac + t.dad + t.dbc + t.dbd) - 2 * (t.dab + t.dcd) = 4 * t.e := by
  simp only [dab, dac, dad, dbc, dbd, dcd]
  omega

end AdditiveFourTree

-- ============================================================================
-- Section 2: Felsenstein Pruning Log-Scaling Invariance
-- ============================================================================

/-- Abstract ordered commutative semiring with positive scaling and a log homomorphism.
    Instantiated by `(ℝ_{≥0}, +, ·, 0, 1)` and `log : ℝ_{>0} → ℝ` without introducing
    any custom global axioms. -/
structure LogScaleAlgebra (V : Type) (L : Type) where
  mul : V → V → V
  add : V → V → V
  scale : V → V → V
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  add_mul_left : ∀ s a b, mul s (add a b) = add (mul s a) (mul s b)
  log : V → L
  ladd : L → L → L
  lsub : L → L → L
  ladd_assoc : ∀ x y z, ladd (ladd x y) z = ladd x (ladd y z)
  ladd_comm : ∀ x y, ladd x y = ladd y x
  lsub_add_cancel : ∀ x y, lsub (ladd x y) y = x
  log_mul : ∀ a b, log (mul a b) = ladd (log a) (log b)
  lzero : L
  ladd_zero : ∀ x, ladd x lzero = x
  lsub_self : ∀ x, lsub x x = lzero
  lsub_ladd_sub_cancel : ∀ a b s, lsub (ladd a s) (ladd b s) = lsub a b

/-- Recursive binary pruning tree over an abstract scalar value `V`. -/
inductive PruneTree (V : Type) where
  | leaf (val : V) : PruneTree V
  | node (scale : V) (left right : PruneTree V) : PruneTree V

section FelsensteinScaling

variable {V L : Type}

/-- Unscaled partial likelihood evaluation (ignoring per-node scale multipliers). -/
def evalUnscaled (alg : LogScaleAlgebra V L) : PruneTree V → V
  | .leaf v => v
  | .node _ l r => alg.mul (evalUnscaled alg l) (evalUnscaled alg r)

/-- Scaled partial likelihood evaluation (multiplying each internal node by `s_u`). -/
def evalScaled (alg : LogScaleAlgebra V L) : PruneTree V → V
  | .leaf v => v
  | .node s l r => alg.mul s (alg.mul (evalScaled alg l) (evalScaled alg r))

/-- Product of all per-node scaling factors `∏_{u} s_u`. -/
def prodScales (alg : LogScaleAlgebra V L) (one : V) : PruneTree V → V
  | .leaf _ => one
  | .node s l r => alg.mul s (alg.mul (prodScales alg one l) (prodScales alg one r))

/-- Sum of log scaling factors `∑_{u} log(s_u)`. -/
def sumLogScales (alg : LogScaleAlgebra V L) : PruneTree V → L
  | .leaf _ => alg.lzero
  | .node s l r => alg.ladd (alg.log s) (alg.ladd (sumLogScales alg l) (sumLogScales alg r))

/-- Core factoring theorem: scaling every internal node by `s_u` multiplies the root
    likelihood by the exact product `∏_{u} s_u`. -/
theorem evalScaled_eq_prodScales_mul_unscaled
    (alg : LogScaleAlgebra V L) (one : V) (h_one : ∀ a, alg.mul one a = a)
    (t : PruneTree V) :
    evalScaled alg t = alg.mul (prodScales alg one t) (evalUnscaled alg t) := by
  induction t with
  | leaf v =>
    simp [evalScaled, prodScales, evalUnscaled, h_one]
  | node s l r ihl ihr =>
    simp only [evalScaled, prodScales, evalUnscaled]
    rw [ihl, ihr]
    -- Rearrange (sl * ul) * (sr * ur) = (sl * sr) * (ul * ur)
    have hswap :
        alg.mul (alg.mul (prodScales alg one l) (evalUnscaled alg l))
                (alg.mul (prodScales alg one r) (evalUnscaled alg r))
        = alg.mul (alg.mul (prodScales alg one l) (prodScales alg one r))
                  (alg.mul (evalUnscaled alg l) (evalUnscaled alg r)) := by
      rw [alg.mul_assoc]
      rw [← alg.mul_assoc (evalUnscaled alg l) (prodScales alg one r) (evalUnscaled alg r)]
      rw [alg.mul_comm (evalUnscaled alg l) (prodScales alg one r)]
      rw [alg.mul_assoc (prodScales alg one r) (evalUnscaled alg l) (evalUnscaled alg r)]
      rw [← alg.mul_assoc]
    rw [hswap, ← alg.mul_assoc]

/-- Exact log-product homomorphism for `sumLogScales`. -/
theorem log_prodScales_eq_sumLogScales
    (alg : LogScaleAlgebra V L) (one : V) (h_log_one : alg.log one = alg.lzero)
    (t : PruneTree V) :
    alg.log (prodScales alg one t) = sumLogScales alg t := by
  induction t with
  | leaf _ =>
    simp [prodScales, sumLogScales, h_log_one]
  | node s l r ihl ihr =>
    simp only [prodScales, sumLogScales]
    rw [alg.log_mul, alg.log_mul, ihl, ihr]

/-- **Main Felsenstein Log-Scaling Theorem**:
    `log L_scaled(t) = log L_unscaled(t) + ∑_{u} log(s_u)`. -/
theorem felsenstein_log_scaling_shift
    (alg : LogScaleAlgebra V L) (one : V)
    (h_one : ∀ a, alg.mul one a = a)
    (h_log_one : alg.log one = alg.lzero)
    (t : PruneTree V) :
    alg.log (evalScaled alg t) = alg.ladd (alg.log (evalUnscaled alg t)) (sumLogScales alg t) := by
  rw [evalScaled_eq_prodScales_mul_unscaled alg one h_one t]
  rw [alg.log_mul]
  rw [log_prodScales_eq_sumLogScales alg one h_log_one t]
  rw [alg.ladd_comm]

/-- **Exact Recovery Theorem**:
    Subtracting `∑ log(s_u)` from the scaled log-likelihood yields the exact unscaled log-likelihood. -/
theorem felsenstein_log_scaling_exact_recovery
    (alg : LogScaleAlgebra V L) (one : V)
    (h_one : ∀ a, alg.mul one a = a)
    (h_log_one : alg.log one = alg.lzero)
    (t : PruneTree V) :
    alg.lsub (alg.log (evalScaled alg t)) (sumLogScales alg t) = alg.log (evalUnscaled alg t) := by
  rw [felsenstein_log_scaling_shift alg one h_one h_log_one t]
  exact alg.lsub_add_cancel _ _

/-- **Likelihood-Ratio Invariance**:
    If two trees/hypotheses share the same total log-scale shift `S`, their scaled log-likelihood
    ratio equals their exact unscaled log-likelihood ratio. -/
theorem felsenstein_likelihood_ratio_invariant
    (alg : LogScaleAlgebra V L) (one : V)
    (h_one : ∀ a, alg.mul one a = a)
    (h_log_one : alg.log one = alg.lzero)
    (t1 t2 : PruneTree V)
    (h_same_scale : sumLogScales alg t1 = sumLogScales alg t2) :
    alg.lsub (alg.log (evalScaled alg t1)) (alg.log (evalScaled alg t2))
      = alg.lsub (alg.log (evalUnscaled alg t1)) (alg.log (evalUnscaled alg t2)) := by
  rw [felsenstein_log_scaling_shift alg one h_one h_log_one t1]
  rw [felsenstein_log_scaling_shift alg one h_one h_log_one t2]
  rw [h_same_scale]
  exact alg.lsub_ladd_sub_cancel _ _ _

/-- **Optimum Preservation**:
    For any ordering `le` on log-likelihoods, comparing recovered scaled log-likelihoods
    `log L_scaled(t) - ∑ log(s_u)` is logically equivalent to comparing true unscaled log-likelihoods. -/
theorem felsenstein_optimum_preserved
    (alg : LogScaleAlgebra V L) (one : V)
    (h_one : ∀ a, alg.mul one a = a)
    (h_log_one : alg.log one = alg.lzero)
    (le : L → L → Prop) (t1 t2 : PruneTree V) :
    le (alg.lsub (alg.log (evalScaled alg t1)) (sumLogScales alg t1))
       (alg.lsub (alg.log (evalScaled alg t2)) (sumLogScales alg t2))
    ↔ le (alg.log (evalUnscaled alg t1)) (alg.log (evalUnscaled alg t2)) := by
  rw [felsenstein_log_scaling_exact_recovery alg one h_one h_log_one t1]
  rw [felsenstein_log_scaling_exact_recovery alg one h_one h_log_one t2]

end FelsensteinScaling

-- ============================================================================
-- Section 3: Robinson-Foulds (RF) Metric Properties on Bipartition Split Lists
-- ============================================================================

section RobinsonFoulds

variable {α : Type} [DecidableEq α]

/-- Elements of `a` not appearing in `b`. -/
def diffList (a b : List α) : List α :=
  a.filter (fun x => !b.contains x)

/-- Exact Robinson-Foulds distance between two bipartition split lists:
    `RF(A, B) = |A \ B| + |B \ A|`. -/
def rfDist (a b : List α) : Nat :=
  (diffList a b).length + (diffList b a).length

private theorem mem_diffList {a b : List α} {x : α} :
    x ∈ diffList a b ↔ x ∈ a ∧ x ∉ b := by
  simp [diffList, List.mem_filter, List.contains_eq_mem]

private theorem diffList_self_nil (a : List α) : diffList a a = [] := by
  unfold diffList
  rw [List.filter_eq_nil_iff]
  intro x hx
  simp [List.contains_eq_mem, hx]

/-- **RF Reflexivity**: `RF(T, T) = 0`. -/
theorem rf_self (a : List α) : rfDist a a = 0 := by
  simp [rfDist, diffList_self_nil]

/-- **RF Symmetry**: `RF(T1, T2) = RF(T2, T1)`. -/
theorem rf_symm (a b : List α) : rfDist a b = rfDist b a := by
  simp only [rfDist]
  omega

/-- **RF Upper Bound**: `RF(T1, T2) ≤ |T1| + |T2|`. -/
theorem rf_le_max (a b : List α) : rfDist a b ≤ a.length + b.length := by
  simp only [rfDist, diffList]
  have h1 : (a.filter (fun x => !b.contains x)).length ≤ a.length := List.length_filter_le _ _
  have h2 : (b.filter (fun x => !a.contains x)).length ≤ b.length := List.length_filter_le _ _
  omega

/-- Helper: length of a `Nodup` list is bounded by another list containing all its elements. -/
private theorem length_le_of_subset_nodup :
    ∀ {xs ys : List α}, xs.Nodup → (∀ x, x ∈ xs → x ∈ ys) → xs.length ≤ ys.length
  | [], _, _, _ => Nat.zero_le _
  | x :: xs, ys, hnd, hsub => by
    have hx_not : x ∉ xs := (List.nodup_cons.mp hnd).1
    have hxs_nd : xs.Nodup := (List.nodup_cons.mp hnd).2
    have hx_ys : x ∈ ys := hsub x (by simp)
    have hlen : xs.length ≤ (ys.erase x).length := by
      apply length_le_of_subset_nodup hxs_nd
      intro y hy
      have hy_ne : y ≠ x := fun heq => hx_not (heq ▸ hy)
      have hy_ys : y ∈ ys := hsub y (by simp [hy])
      exact List.mem_erase_of_ne hy_ne |>.mpr hy_ys
    have herase : (ys.erase x).length + 1 = ys.length := by
      rw [List.length_erase_of_mem hx_ys]
      have hpos : 0 < ys.length := List.length_pos_of_mem hx_ys
      omega
    simp only [List.length_cons]
    omega

/-- Helper: `diffList` preserves `Nodup`. -/
private theorem nodup_diffList {a b : List α} (ha : a.Nodup) : (diffList a b).Nodup := by
  exact ha.filter _

/-- Helper: directed difference triangle inequality `|A \ C| ≤ |A \ B| + |B \ C|` for `Nodup` `A`. -/
private theorem diffList_triangle {a b c : List α} (ha : a.Nodup) :
    (diffList a c).length ≤ (diffList a b).length + (diffList b c).length := by
  have hnd : (diffList a c).Nodup := nodup_diffList ha
  have hsub : ∀ x, x ∈ diffList a c → x ∈ diffList a b ++ diffList b c := by
    intro x hx
    rw [mem_diffList] at hx
    by_cases hxb : x ∈ b
    · exact List.mem_append_right _ (mem_diffList.mpr ⟨hxb, hx.2⟩)
    · exact List.mem_append_left _ (mem_diffList.mpr ⟨hx.1, hxb⟩)
  have hle := length_le_of_subset_nodup hnd hsub
  rw [List.length_append] at hle
  exact hle

/-- **RF Triangle Inequality**: `RF(A, C) ≤ RF(A, B) + RF(B, C)` for deduplicated split lists. -/
theorem rf_triangle {a b c : List α} (ha : a.Nodup) (hc : c.Nodup) :
    rfDist a c ≤ rfDist a b + rfDist b c := by
  have h1 := diffList_triangle (a := a) (b := b) (c := c) ha
  have h2 := diffList_triangle (a := c) (b := b) (c := a) hc
  simp only [rfDist]
  omega

/-- **RF Identity Characterization**: `RF(A, B) = 0 ↔ ∀ x, x ∈ A ↔ x ∈ B`. -/
theorem rf_eq_zero_iff (a b : List α) : rfDist a b = 0 ↔ ∀ x, x ∈ a ↔ x ∈ b := by
  constructor
  · intro h x
    simp only [rfDist] at h
    have h1 : diffList a b = [] := List.eq_nil_of_length_eq_zero (by omega)
    have h2 : diffList b a = [] := List.eq_nil_of_length_eq_zero (by omega)
    constructor
    · intro hxa
      by_cases hxb : x ∈ b
      · exact hxb
      · have : x ∈ diffList a b := mem_diffList.mpr ⟨hxa, hxb⟩
        simp [h1] at this
    · intro hxb
      by_cases hxa : x ∈ a
      · exact hxa
      · have : x ∈ diffList b a := mem_diffList.mpr ⟨hxb, hxa⟩
        simp [h2] at this
  · intro hiff
    have h1 : diffList a b = [] := by
      rw [diffList, List.filter_eq_nil_iff]
      intro x hx
      simp [List.contains_eq_mem, (hiff x).mp hx]
    have h2 : diffList b a = [] := by
      rw [diffList, List.filter_eq_nil_iff]
      intro x hx
      simp [List.contains_eq_mem, (hiff x).mpr hx]
    simp [rfDist, h1, h2]

end RobinsonFoulds

-- Axiom audit: verify all key theorems rely strictly on standard Lean kernel axioms (no `sorryAx`).
#print axioms AdditiveFourTree.nj_q_identifies_true_cherry
#print axioms AdditiveFourTree.nj_branch_len_a
#print axioms AdditiveFourTree.nj_internal_edge_recovery
#print axioms AdditiveFourTree.bme_nni_swap_ac_strictly_worse
#print axioms felsenstein_log_scaling_shift
#print axioms felsenstein_likelihood_ratio_invariant
#print axioms felsenstein_optimum_preserved
#print axioms rf_self
#print axioms rf_symm
#print axioms rf_triangle
#print axioms rf_eq_zero_iff

end ZPhy.Proofs
