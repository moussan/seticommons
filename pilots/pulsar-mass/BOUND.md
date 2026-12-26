# The minimum mass for two phase-locked tones

## Power normalization

Let $\Omega=2\pi f$ be the stellar angular rotation frequency, $d$ the distance and $h_{\rm sd}$ the usual **single** $2f$ strain if all spin-down power went into that mode. Put $x=\cos\iota$. From [LVK equations 1–3 and 6](https://arxiv.org/pdf/2501.01495#page=13) the plus and cross polarization amplitudes, ignoring signs, are

$$
(A_{1+},A_{1\times})=\tfrac12 C_{21}\sqrt{1-x^2}(x,1),\qquad
(A_{2+},A_{2\times})=C_{22}(1+x^2,2x).
$$

Average the sum of the squared polarizations over emission directions, not the detector sky response. With uniform $x$ on $[-1,1]$, the means are $C_{21}^2/5$ and $16 C_{22}^2/5$. The [wave energy flux](https://arxiv.org/pdf/1304.0210#page=2) is proportional to the time average of the squared time derivatives. Thus the second tone gains another factor of four. The two tones are orthogonal over complete rotations. For a slowly evolving source,

$$
P_{\rm GW}=\frac{c^3d^2\Omega^2}{40G}(C_{21}^2+64C_{22}^2),\qquad
\eta=\frac{P_{\rm GW}}{P_{\rm sd}}=\left(\frac{C_{21}}{4h_{\rm sd}}\right)^2+\left(\frac{2C_{22}}{h_{\rm sd}}\right)^2.
$$

Equal luminosities require $C_{21}=8C_{22}$. With thresholds $U_1,U_2$ define $a=(U_1/(4h_{\rm sd}))^2$ and $b=(2U_2/h_{\rm sd})^2$. If $q$ is the share of GW power at $2f$, a point at fixed $\eta>0$ stays in the rectangle exactly when

$$
\max(0,1-a/\eta)\le q\le\min(1,b/\eta).
$$

An empty interval excludes the entire curve from the rectangle. These are statements about coordinates in the published amplitude model.

## A bound using positive mass

In a frame rigidly rotating about $z$, write $A_{ij}=\int x_i x_j\,dm$ for the second moment of the **added** distribution. This is the uncentered matrix about the stellar centre, without trace removal. Define

$$
D=|A_{xx}-A_{yy}+2i A_{xy}|,\quad E=|A_{xz}+i A_{yz}|,\quad S=\operatorname{tr}A.
$$

In the inertial frame the two complex expressions acquire phases $2\Omega t$ and $\Omega t$. Use the slow-motion mass quadrupole formula. With sightline in the xz plane and polarization basis $p=(\cos\iota,0,-\sin\iota),\,s=(0,1,0)$, the cross polarization is $2G\,p^T\ddot A\,s/(c^4d)$. Trace removal drops out. The oscillating amplitudes of $A_{xy}$ and $A_{zy}$ are $D/2$ and $E$. Matching the two cross polarizations above gives

$$
C_{22}=\frac{2G\Omega^2D}{c^4d},\qquad C_{21}=\frac{4G\Omega^2E}{c^4d}.
$$

Write $Q=\sqrt{\eta}\,h_{\rm sd}c^4d/(4G\Omega^2)$. Then $D=Q\sqrt q$ and $E=4Q\sqrt{1-q}$.

**Claim.** For nonnegative mass $M$ within spherical radius $R$, allowing arbitrary relative phase of the two tones,

$$
MR^2\ge S\ge Q F(q),\qquad
F(q)=\begin{cases}
8\sqrt{2(1-q)}-\sqrt q & 0\le q\le 8/9,\\
16/\sqrt q-15\sqrt q & 8/9\le q\le1.
\end{cases}
$$

**Proof.** The first inequality follows by integrating squared radius. Rotate in the xy plane to diagonalize the transverse block. Its eigenvalues are $u,u-D$ with $u\ge D$. By Cauchy–Schwarz applied along the transverse direction of $(A_{xz},A_{yz})$, $E^2\le u A_{zz}$. For $E=0$ the same inequality is trivial. Hence $S\ge 2u-D+E^2/u$. For nonzero emission the minimum is attained at $u=\max(D,E/\sqrt 2)$. Substitution gives the two branches. Both decrease with $q$ and agree at $8/9$.

Equality is possible for an instantaneous geometry. Sum the outer products of $(\sqrt u,0,E/\sqrt u)$ and $(0,\sqrt{u-D},0)$. For each nonzero vector $v$, put mass $\|v\|^2/R^2$ in an equal antipodal pair at radius $R$ along $v$. This realizes the matrix with zero net displacement. It provides no mechanism to maintain the geometry.

## Applying the result

For any nonempty interval, choose the largest permitted $q$ to minimize mass. Conversely, fixing a budget $M$ requires $F(q)\le MR^2/Q$. The minimum $q$ meeting this condition also gives a minimum $C_{22}=h_{\rm sd}\sqrt{\eta q}/2$. That comparison uses just one marginal threshold. Increasing the requested power can only increase the mass needed inside the rectangle, since $Q$ grows and the largest allowed $q$ cannot grow.

For Vela with the example mass cap the active branch has $q=b/\eta<8/9$. Setting $K=Q/(\sqrt{\eta}\,M_\oplus R^2)$ gives the independent inversion

$$
\eta_{\max}=b+\left(\frac{0.1/K+\sqrt b}{8\sqrt2}\right)^2.
$$

Check the branch, $a+b$ and the spin budget before using this expression. The general calculation uses bisection.

## Dynamics limit the interpretation

For rigid motion the angular momentum perpendicular to the spin axis has magnitude $\Omega E$. A fixed nonzero $E$ in the rotating frame requires a torque of magnitude $\Omega^2 E$ on this component. Free equatorial orbits have $E=0$. An isolated, uniformly rotating rigid body about a principal axis cannot supply the low-frequency term. Support, compensating internal angular momentum, or non-rigid dynamics would need a separate model. Any carrier or stellar response that contributes additional coherent quadrupole radiation may invalidate the mapping. The bound concerns moving positive added mass alone, not a signed density perturbation of a neutron star. It does not apply to an arbitrary transmitter.
