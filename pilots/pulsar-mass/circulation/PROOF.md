# An internal speed bound from steady second moments

Use Cartesian axes rotating with the pattern at angular velocity $\Omega\hat z$. Integrals below are over the same closed distribution of mass M at radius at most R. Write $X=\int x^2dm$, and similarly Y and Z. Let $T=MR^2$ and $P=X+Y$. Choose the transverse axes so that $\int xz\,dm=E\ge0$ and $\int yz\,dm=0$. Let $D=|\int (x+iy)^2dm|$. Then $|X-Y|\le D$ and $P+Z\le T$.

For a proposed wave luminosity fraction $\eta$ of spin-down and fraction q of that luminosity in the high tone, the [quadrupole conversion](../BOUND.md) gives

$$
Q=\frac{\sqrt\eta\,h_{\rm sd} c^4d}{4G\Omega^2},\quad
D=Q\sqrt q,\quad E=4Q\sqrt{1-q}.
$$

The upper strain threshold $U_2$ at twice the spin rate requires $q\le (2U_2/h_{\rm sd})^2/\eta$. The lower tone requires $q\ge 1-(U_1/(4h_{\rm sd}))^2/\eta$. Intersect with the unit interval. For the reference case q cannot exceed 0.057826.

## Proposition

Let u be the velocity relative to the pattern. Assume stationary second moments and zero total transverse angular momentum for the added matter. For $E>0$ the mass-weighted RMS speed obeys

$$
u_{\rm rms}\ \ge\ \frac{(1+\sqrt{2})\Omega E}{2\sqrt{M(T+D-E^2/T)}}.
$$

If $E=0$ there is no positive lower bound from this argument. A purely rigid motion with $E>0$ would have angular momentum component $-\Omega E$ along x. Without a compensator it would require torque of magnitude $\Omega^2E$ to rotate this vector. A steady closed current can instead carry opposite angular momentum.

**Proof.** For motion relative to the pattern, constancy of the yz and xy moments gives

$$
\int(yu_z+zu_y)\,dm=0,\qquad \int(yu_x+xu_y)\,dm=0.
$$

Cancellation of the x component of angular momentum requires $\int(yu_z-zu_y)\,dm=\Omega E$. Thus the two terms have integrals $a$ and $-a$, respectively, where $a=\Omega E/2$. Cauchy–Schwarz gives $\int u_z^2dm\ge a^2/Y$. For any scalar k, the second moment identity gives

$$
\int[-kyu_x+(z-kx)u_y]\,dm=-a.
$$

The integrated squared norm of the two coefficients is $Z-2kE+k^2P$, minimized at $k=E/P$. A second use of Cauchy–Schwarz therefore yields

$$
M u_{\rm rms}^2\ge a^2(1/Y+1/B),\qquad B=Z-E^2/P.
$$

If either Y or B vanishes, the nonzero required integral is impossible at finite speed. Otherwise $(1/Y+1/B)(2Y+B)\ge(1+\sqrt2)^2$. Since $2Y\le P+D$ and $P\le T$, we have $2Y+B\le T+D-E^2/T$. This proves the result. The numerator decreases and the denominator increases with q, so the upper allowed q gives a conservative floor over all allowed splits. Taking a larger mass or radius weakens the bound.

As a check, retain P in the denominator before the last relaxation. Minimize $2/(P+D)+1/(T-P-E^2/P)$ over the positive-denominator interval. The objective is convex there. The [numerical check](check.py) drops additional geometric restrictions, so the minimum need not be achieved by physical matter.

## A configuration with no net transverse angular momentum

Take $q=0.05$ and put mass fraction $g=0.45$ in a uniform circular ring of radius R in the yz plane. Its matter circulates about positive x in the pattern frame at speed $v=\Omega E/(gMR)$. The ring contributes diagonal moments $(0,gT/2,gT/2)$ and angular momentum $gMRv$ along x from circulation.

Define $X_p=D+gT/2$ and $Z_p=E^2/X_p$. Place mass fraction $(X_p+Z_p)/T$ in two antipodal fixed locations of radius R with direction proportional to $(\sqrt{X_p},0,\sqrt{Z_p})$. They contribute the required cross moment and restore the required high-tone difference $X-Y=D$. Use an isotropic second moment for the remaining mass by placing it equally at the ends of three orthogonal diameters rotated away from the ring. These points leave both harmonic moments unchanged.

The ring and pair together give $J_x=-\Omega E+gMRv=0$ and $J_y=0$. The RMS relative speed is $\sqrt g\,v$. A uniform continuum ring is the analytical model. The code uses 64 equally spaced samples of that ring, exact for the required angular moments. Its 128 time samples check only the kinematics. Internal forces that constrain the motion and any mass they require are outside the construction.
