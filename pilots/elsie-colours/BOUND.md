# The colour envelope with partial saturation

[Back to the pilot](README.md) · [Calculation](analyze.py) · [Numerical cross-checks](checks.csv)

This derivation concerns wavelength-independent surface weights. All wavelengths represent point samples. Write b = D_B/D_i and m = D_r/D_i for dip depth ratios, using i and r as shorthand for i′ and r′. Assume D_i > 0. Set

$$p=\frac{\log(\lambda_i/\lambda_r)}{\log(\lambda_i/\lambda_B)},\qquad
X=(\lambda_i/\lambda_B)^A,\qquad Y=X^p.$$

Here 0 < p < 1 and A > 0 is an assumed upper bound on nonnegative opacity slopes. Give each patch a weight equal to its share of the lost i′ light. This makes (b,m) a convex combination of normalized patch colours. Grey light loss gives the point (1,1).

## 1. A single patch

Let x and y be the patch’s blue and middle optical depths divided by its red optical depth. One power law gives y = x^p and 1 ≤ x ≤ X. Several power laws added in optical depth along a ray give y ≤ x^p by concavity, weighting by the i′ optical depth of each component. They also give y ≥ 1 + (x−1)(Y−1)/(X−1) by the chord inequality.

Put z = exp(−τ) for red optical depth τ and S(x,z) = (1−z^x)/(1−z). Then b = S(x,z) and m = S(y,z). At fixed x and z the largest m occurs for y = x^p. The lower chord survives attenuation because S is increasing and concave in x and S(1,z) = 1. In particular,

$$m\ge 1+(b-1)(Y-1)/(X-1).$$

Here and below the thin and fully saturated endpoints use limits.

## 2. Which slope maximizes m at fixed b?

For b > 1 and y = x^p put t = 1−z. Define u(t) = log(−log(1−t)) on (0,1). Direct substitution gives

$$u(tm)=(1-p)u(t)+p\,u(tb).$$

Define H by H(u(t)) = t u′(t). Its expansion is

$$H(v)=\frac{\exp(\exp v)-1}{\exp v}=\sum_{k=0}^{\infty}\frac{\exp(kv)}{(k+1)!}.$$

H is positive and convex. Differentiate at fixed b with respect to log t. By Jensen’s inequality,

$$H(u(tm))\frac{d\log m}{d\log t}=(1-p)H(u(t))+pH(u(tb))-H(u(tm))\ge 0.$$

For fixed t, b increases with x. For fixed x > 1, b decreases with t because it is the secant slope from zero of the concave function 1−(1−t)^x. Thus at fixed b, larger x requires larger t and raises the maximum m. Take x = X. Define F(b) by the parametric curve

$$b=S(X,z),\qquad F(b)=S(Y,z),\qquad 0\le z\le1.$$

The thin approximation alone would give the upper edge b^p. This smaller edge need not hold at finite optical depth.

## 3. Can a mixture exceed the curve?

Differentiation gives

$$\frac{\partial S(a,z)}{\partial z}=
\frac{a(a-1)}{(1-z)^2}\int_z^1 (1-s)s^{a-2}\,ds.$$

Consequently F′ is Y(Y−1)/[X(X−1)] times a weighted mean of the decreasing function s^(Y−X) over [z,1], with positive weight (1−s)s^(X−2). As z increases, the highest values are removed. Thus F′ decreases as b increases. F is increasing and concave, so all mixtures obey m ≤ F(b). The lower chord in section 1 also holds for mixtures. In the closure, without an area constraint, the whole region between the chord and the curve is obtainable by convex combinations.

## 4. Bound on grey share

With grey share g and remaining share h = 1−g > 0, the required non-grey blue ratio is q = 1+(b−1)/h. Hence

$$q\le X,\qquad m\le 1+h\,[F(q)-1].$$

At fixed b > 1 the right side is nondecreasing in h by concavity of F and F(1) = 1. The least possible h gives the greatest g. Check 1 ≤ b ≤ X, the lower chord and F first. If those fail, there is no central model. At (1,1), g = 1 is possible. Otherwise, search h between (b−1)/(X−1) and 1. At an interior limiting h, one patch with slope A and one grey patch attain the boundary.

For geometrical feasibility at a particular i′ depth d, the needed area of fully opaque and non-grey patches on a uniform disk is

$$d\left[g+\sum_j\frac{w_j}{1-\exp(-\tau_j)}\right]\le1,\qquad \sum_j w_j=1-g.$$

Infinitesimal optical depths can violate this at finite d. The envelope remains an outer bound. [The examples](models.csv) check area explicitly for d = 0.01. A linear program separately enforces this inequality for a finite grid of patch types. No general attainment is claimed with a finite area cap.

## 5. Uncertainty

For fitted ratios with unbiased Gaussian marginal errors, use z* = Φ⁻¹(1−0.05/3) ≈ 2.128. Allow both tails of b and the lower tail of m. A union bound covers all three inequalities with probability at least 95% regardless of dependence. For an absolute systematic allowance δ, expand the interval for b and lower the constraint on m by δ. Write b_lo, b_hi and m_lo for those limits. For each h it is necessary that

$$1+h(X-1)\ge b_{\rm lo},\qquad
1+h\,[F(\min(X,1+(b_{\rm hi}-1)/h))-1]\ge m_{\rm lo}.$$

The code inverts both monotone conditions and takes the smaller upper limit on g. For h = 0 the right model colour is unity. An empty relaxed set means incompatibility. These conditions may admit unattainable mixtures, which can only weaken this bound. The quoted sampling model is an assumption about published fits, not evidence for their actual coverage.

## 6. A separate infrared test

For a screen grey through K and extra components that only remove light, g ≥ 0.5 implies T = D_K−0.5 D_i ≥ 0. Let the two depth errors be jointly Gaussian with the same known marginal standard deviation s and correlation ρ. Then sd(T) = s√(1.25−ρ) ≤ 1.5s. Reject only for measured T below −1.644854 × 1.5s. At an assumed dust-only K/i′ ratio r below 0.5, worst-case 90% power requires

$$s\le\frac{D_i(0.5-r)}{1.5\,[\Phi^{-1}(0.95)+\Phi^{-1}(0.90)]}.$$

For the synthetic 1% event and r = 0.1613102 this is 0.00077157 in relative flux. This design calculation assumes a fixed target, no trigger selection on test noise and negligible residual bias. It cannot be transferred to arbitrary dust colours.
