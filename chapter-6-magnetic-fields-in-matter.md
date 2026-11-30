# Chapter 6: Magnetic Fields in Matter

**Contents**

1. [Force on a magnetic dipole](#1-force-on-a-magnetic-dipole)
2. [Torque on a magnetic dipole](#2-torque-on-a-magnetic-dipole)
3. [Effect of a magnetic field on atomic orbits](#3-effect-of-a-magnetic-field-on-atomic-orbits)
4. [Magnetization](#4-magnetization)
5. [Bound currents](#5-bound-currents)
6. [Example: uniformly magnetized sphere](#6-example-uniformly-magnetized-sphere)
7. [B inside matter](#7-b-inside-matter)
8. [The auxiliary field H](#8-the-auxiliary-field-h)
9. [Linear media](#9-linear-media)
10. [Ferromagnetism](#10-ferromagnetism)
11. [Example: magnetic scalar potential](#11-example-magnetic-scalar-potential)
12. [Interaction energy of two dipoles](#12-interaction-energy-of-two-dipoles)

---

## 1. Force on a magnetic dipole

The force on a localized current distribution $`\vec{J}(\vec{r}\,')`$ in a field $`\vec{B}`$ is:

```math
\vec{F} = \int d^3r'\,\vec{J}(\vec{r}\,')\times\vec{B}(\vec{r}\,')
```

Since $`\vec{J}`$ is localized, expand $`\vec{B}`$ in a Taylor series about the origin:

```math
B_k(\vec{r}\,') = B_k(0) + \vec{r}\,'\cdot\nabla' B_k(0) + \dots
```

In index notation the force is then:

```math
F_k = \varepsilon_{klm}\int d^3r'\,J_l(\vec{r}\,')\left(B_m(0) + \vec{r}\,'\cdot\nabla' B_m(0) + \dots\right)
```

We showed before that $`\int d^3r'\,J_l(\vec{r}\,') = 0`$ for a steady, localized current. So the first term drops out, and $`(\nabla_i B_m)(0)`$ is just a constant:

```math
F_k = \varepsilon_{klm}\left(\int d^3r'\,J_l\,r'_i\right)(\nabla_i B_m)(0) + \dots
```

**Step 1: rewrite the integral with $`\vec{m}`$.** For a steady current, $`\int d^3r'\,(J_i r'_j + J_j r'_i) = 0`$. So only the antisymmetric part of $`\int J_l\,r'_i`$ survives:

```math
\int d^3r'\,J_l\,r'_i = \int d^3r'\,\tfrac{1}{2}\left(J_l r'_i - J_i r'_l\right)
```

The magnetic dipole moment is $`\vec{m} = \frac{1}{2}\int d^3r'\,(\vec{r}\,'\times\vec{J})`$, so $`m_j = \frac{1}{2}\varepsilon_{jan}\int d^3r'\,r'_a J_n`$. Using $`\varepsilon_{jil}\,\varepsilon_{jan} = \delta_{ia}\delta_{ln} - \delta_{in}\delta_{la}`$:

```math
\varepsilon_{jil}\,m_j = \tfrac{1}{2}\int d^3r'\left(r'_i J_l - r'_l J_i\right) = \int d^3r'\,J_l\,r'_i
```

So $`\int d^3r'\,J_l\,r'_i = \varepsilon_{ilj}\,m_j`$.

**Step 2: contract the Levi-Civita symbols.**

```math
F_k = \varepsilon_{klm}\,\varepsilon_{ilj}\,m_j\,(\nabla_i B_m)(0)
```

Using $`\varepsilon_{klm}\,\varepsilon_{ilj} = \varepsilon_{lmk}\,\varepsilon_{lji} = \delta_{mj}\delta_{ki} - \delta_{mi}\delta_{kj}`$:

```math
F_k = -\left(\delta_{kj}\delta_{mi} - \delta_{ki}\delta_{mj}\right)m_j\,\nabla_i B_m(0) = -m_k\,\nabla_i B_i(0) + m_j\,\nabla_k B_j(0)
```

**Step 3: vector form.** With $`\vec{m}`$ constant:

```math
\vec{F} = -\vec{m}\,(\nabla\cdot\vec{B}) + \nabla(\vec{m}\cdot\vec{B})
```

But $`\nabla\cdot\vec{B} = 0`$, so the force on a magnetic dipole is:

```math
\vec{F} = \nabla(\vec{m}\cdot\vec{B})
```

**Compare to the electric case.** The force on an electric dipole is $`\vec{F} = (\vec{p}\cdot\nabla)\vec{E}`$. In components:

```math
F_k = p_j(\nabla_j E_k) = p_j(\nabla_k E_j) = \nabla_k(p_j E_j) \qquad \text{since}\quad \nabla\times\vec{E} = 0
```

So $`\vec{F} = \nabla(\vec{p}\cdot\vec{E})`$. This has the same form as the magnetic result.

## 2. Torque on a magnetic dipole

The torque on the current distribution is:

```math
\vec{N} = \int d^3r'\,\vec{r}\,'\times\left(\vec{J}(\vec{r}\,')\times\vec{B}(\vec{r}\,')\right)
```

Taylor expand $`\vec{B}`$ and keep the leading term:

```math
\vec{N} = \int d^3r'\,\vec{r}\,'\times\left(\vec{J}(\vec{r}\,')\times\vec{B}(0)\right) + \dots
```

**Step 1: expand the triple product.** Using $`\varepsilon_{klm}\,\varepsilon_{mpn} = \delta_{kp}\delta_{ln} - \delta_{kn}\delta_{lp}`$:

```math
N_k = \varepsilon_{klm}\int d^3r'\,r'_l\,\varepsilon_{mpn}J_p B_n = \left(\delta_{kp}\delta_{ln} - \delta_{kn}\delta_{lp}\right)\int d^3r'\,r'_l J_p B_n = \int d^3r'\left(r'_n J_k B_n - r'_p J_p B_k\right)
```

```math
\vec{N} = \int d^3r'\left((\vec{r}\,'\cdot\vec{B})\,\vec{J} - (\vec{r}\,'\cdot\vec{J})\,\vec{B}\right)
```

We showed before that $`\int d^3r'\,(J_i r'_j + J_j r'_i) = 0`$. Setting $`i = j`$ and summing gives $`\int d^3r'\,\vec{r}\,'\cdot\vec{J} = 0`$, so the second term vanishes:

```math
\vec{N} = \int d^3r'\,(\vec{r}\,'\cdot\vec{B})\,\vec{J}
```

**Step 2: use $`\vec{m}`$ again.** From Section 1, $`\int d^3r'\,r'_i J_k = \varepsilon_{ikj}\,m_j`$:

```math
N_k = B_i\int d^3r'\,r'_i J_k = \varepsilon_{ikj}\,m_j B_i = \varepsilon_{kji}\,m_j B_i = (\vec{m}\times\vec{B})_k
```

So the torque on a magnetic dipole is:

```math
\vec{N} = \vec{m}\times\vec{B}
```

This is the same as for an electric dipole, $`\vec{N} = \vec{p}\times\vec{E}`$.

## 3. Effect of a magnetic field on atomic orbits

A magnetic field changes the dipole moment of an atom, and the change always points against $`\vec{B}`$. This is a crude classical model, but it shows where diamagnetism comes from.

**Setup.** Put a positive charge $`+Ze`$ at the origin. An electron (charge $`-e`$, mass $`m_e`$) orbits it in the $`xy`$-plane, in a circle of radius $`R`$ with speed $`v`$ in the $`\hat{\phi}`$ direction.

The electric attraction on the electron is:

```math
\vec{F}_E = \frac{(-e)(Ze)}{4\pi\varepsilon_0 R^2}\,\hat{r}
```

For circular motion, this must equal the centripetal force $`m_e v^2/R`$:

```math
\frac{Ze^2}{4\pi\varepsilon_0 R^2} = \frac{m_e v^2}{R}
```

**The orbit as a current loop.** The period is $`T = 2\pi/\omega = 2\pi R/v`$. The time-averaged current of the electron is:

```math
I = \frac{e}{T} = \frac{ev}{2\pi R}
```

So the electron creates a magnetic dipole moment. Start from the general formula $`\vec{m} = \frac{1}{2}\int d^3r'\,(\vec{r}\,'\times\vec{J})`$. For a thin current loop, $`\vec{J}\,d^3r' \to I\,d\vec{l}`$:

```math
\vec{m} = \frac{I}{2}\oint \vec{r}\times d\vec{l}
```

On the orbit, $`\vec{r} = R\hat{s}`$. The electron has negative charge, so the current flows opposite to its motion, along $`-\hat{\phi}`$. So $`d\vec{l} = -R\,d\phi\,\hat{\phi}`$, and using $`\hat{s}\times\hat{\phi} = \hat{z}`$:

```math
\vec{r}\times d\vec{l} = R\,\hat{s}\times\left(-R\,d\phi\,\hat{\phi}\right) = -R^2\,d\phi\,\hat{z} \quad\Longrightarrow\quad \vec{m} = \frac{I}{2}\int_0^{2\pi}\left(-R^2\,\hat{z}\right)d\phi = -I\pi R^2\,\hat{z}
```

This is the usual "$`m`$ = current $`\times`$ area" for a flat loop. Substituting $`I = ev/(2\pi R)`$:

```math
\vec{m} = -I\pi R^2\,\hat{z} = -\tfrac{1}{2}evR\,\hat{z}
```

**Turn on a field.** Now introduce $`\vec{B} = B\hat{z}`$. The electron feels a magnetic force:

```math
-e(\vec{v}\times\vec{B}) = -e\left(v\,\hat{\phi}\times B\,\hat{z}\right) = -evB\,\hat{s}
```

This points toward the center, so it adds to the attraction. Balance attraction and centripetal force with a new speed $`v'`$:

```math
\frac{Ze^2}{4\pi\varepsilon_0 R^2} + ev'B = \frac{m_e v'^2}{R}
```

**Solve for the change in speed.** Let $`v' = v + \Delta v`$, and assume $`B`$ is small so $`\Delta v`$ is small. Neglect $`(\Delta v)^2`$ and any change in $`R`$:

```math
\frac{Ze^2}{4\pi\varepsilon_0 R^2} + e(v+\Delta v)B = \frac{m_e}{R}\left(v^2 + 2v\,\Delta v\right)
```

Subtract the original balance equation:

```math
e\,v'B = \frac{2m_e v}{R}\,\Delta v \approx \frac{2m_e v'}{R}\,\Delta v \quad\Longrightarrow\quad \Delta v \approx \frac{eRB}{2m_e}
```

So when $`\vec{B}`$ is turned on, the electron speeds up. In terms of $`w = vR`$, the same result is $`\Delta w = eBR^2/(2m_e)`$.

**Note.** The speed-up (work done) actually comes from the electric field made by the changing magnetic field. $`\vec{B}`$ itself still does no work.

**Change in the dipole moment.**

```math
\Delta\vec{m} = -\tfrac{1}{2}eR\,(\Delta v)\,\hat{z} = -\frac{e^2R^2}{4m_e}\,\vec{B}
```

The change in $`\vec{m}`$ is opposite to $`\vec{B}`$. If the electron circled the other way, $`\vec{B}`$ would slow it down. Then $`\vec{m}`$, which now points along $`+\hat{z}`$, gets smaller, so the change is still in the $`-\hat{z}`$ direction.

**Main point.** A magnetic field gives each atom a change in dipole moment antiparallel to $`\vec{B}`$. This is **diamagnetism**.

## 4. Magnetization

In a magnetic field, matter becomes magnetized. We model matter as a continuous density of magnetic dipoles. Normally the dipoles point in random directions, so the material shows no magnetization. In a $`\vec{B}`$ field, two things happen:

1. Dipoles tend to line up with $`\vec{B}`$, because of the $`\vec{m}\times\vec{B}`$ torques. This is **paramagnetism**.
2. Induced dipoles tend to line up against $`\vec{B}`$. This is **diamagnetism**.
3. **Ferromagnetism** is a third class, discussed later.

Diamagnetism is always present, but it is a much weaker effect than paramagnetism:

- Diamagnetism is seen only in atoms with an even number of electrons, where there is no paramagnetism to hide it.
- Paramagnetism comes from the dipole moments of the spins of unpaired electrons.

Whatever the cause, the state of magnetic polarization is described by an axial vector field, the **magnetization** $`\vec{M}`$:

```math
\vec{M} = \text{magnetic dipole moment per unit volume}
```

$`\vec{M}`$ is the magnetic analog of $`\vec{P}`$ in electrostatics. We now need to understand:

- (a) how to find $`\vec{M}`$, and
- (b) what $`\vec{B}`$ field $`\vec{M}`$ produces.

## 5. Bound currents

The field of a magnetized object is the same as the field of a "bound" volume current $`\vec{J}_b`$ inside it plus a "bound" surface current $`\vec{K}_b`$ on its surface.

The vector potential at $`\vec{r}`$ of a single dipole $`\vec{m}`$ at $`\vec{r}\,'`$ is:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\,\frac{\vec{m}\times(\vec{r}-\vec{r}\,')}{|\vec{r}-\vec{r}\,'|^3}
```

So the vector potential of a magnetized object is:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int d^3r'\,\frac{\vec{M}(\vec{r}\,')\times(\vec{r}-\vec{r}\,')}{|\vec{r}-\vec{r}\,'|^3}
```

Here $`\vec{M}`$ is a macroscopic average: it smooths over the small distance scale of individual atoms.

**Step 1: write the kernel as a gradient.**

```math
\frac{\vec{r}-\vec{r}\,'}{|\vec{r}-\vec{r}\,'|^3} = \nabla'\left(\frac{1}{|\vec{r}-\vec{r}\,'|}\right) \quad\Longrightarrow\quad \vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int d^3r'\,\vec{M}(\vec{r}\,')\times\nabla'\left(\frac{1}{|\vec{r}-\vec{r}\,'|}\right)
```

**Step 2: a product rule for the curl.** For a scalar $`s`$ and a vector $`\vec{a}`$:

```math
\left(\nabla\times(s\vec{a})\right)_k = \varepsilon_{klm}\nabla_l(s\,a_m) = \varepsilon_{klm}(\nabla_l s)\,a_m + \varepsilon_{klm}\,s\,(\nabla_l a_m) = -(\vec{a}\times\nabla s)_k + s\,(\nabla\times\vec{a})_k
```

Let $`\vec{a} = \vec{M}(\vec{r}\,')`$ and $`s = 1/|\vec{r}-\vec{r}\,'|`$, and replace $`\nabla`$ by $`\nabla'`$. Then $`\vec{a}\times\nabla' s = s\,\nabla'\times\vec{a} - \nabla'\times(s\vec{a})`$, so:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int d^3r'\left\{\frac{1}{|\vec{r}-\vec{r}\,'|}\,\nabla'\times\vec{M} - \nabla'\times\left(\frac{\vec{M}(\vec{r}\,')}{|\vec{r}-\vec{r}\,'|}\right)\right\}
```

**Step 3: a divergence theorem for the curl.** Take any vector field $`\vec{v}`$ and a constant vector $`\vec{c}`$. Apply the divergence theorem to $`\vec{v}\times\vec{c}`$:

```math
\int_V \nabla\cdot(\vec{v}\times\vec{c})\,d^3r = \oint_S (\vec{v}\times\vec{c})\cdot d\vec{a}
```

On the left, $`\nabla_i\,\varepsilon_{ijk}v_j c_k = c_k\,\varepsilon_{kij}\nabla_i v_j = \vec{c}\cdot(\nabla\times\vec{v})`$. On the right, $`\varepsilon_{ijk}v_j c_k\,da_i = -c_k\,\varepsilon_{kji}v_j\,da_i = -\vec{c}\cdot(\vec{v}\times d\vec{a})`$. So:

```math
\vec{c}\cdot\int_V(\nabla\times\vec{v})\,d^3r = -\vec{c}\cdot\oint_S \vec{v}\times d\vec{a}
```

This holds for any constant $`\vec{c}`$, so:

```math
\int_V(\nabla\times\vec{v})\,d^3r = -\oint_S \vec{v}\times d\vec{a}
```

**Step 4: put it together.** Use this on the second term of $`\vec{A}`$:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int d^3r'\,\frac{\nabla'\times\vec{M}(\vec{r}\,')}{|\vec{r}-\vec{r}\,'|} + \frac{\mu_0}{4\pi}\oint_S\frac{\vec{M}(\vec{r}\,')\times d\vec{a}\,'}{|\vec{r}-\vec{r}\,'|}
```

The first term is the potential of a volume current, and the second is the potential of a surface current. Define:

```math
\vec{J}_b = \nabla\times\vec{M} \qquad\qquad \vec{K}_b = \vec{M}\times\hat{n}
```

Here $`\hat{n}`$ is the outward normal of the surface of the material. Then:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int\frac{\vec{J}_b(\vec{r}\,')}{|\vec{r}-\vec{r}\,'|}\,d^3r' + \frac{\mu_0}{4\pi}\oint_S\frac{\vec{K}_b(\vec{r}\,')}{|\vec{r}-\vec{r}\,'|}\,da'
```

So the $`\vec{A}`$ and $`\vec{B}`$ fields of a block with magnetization $`\vec{M}`$ are the same as those of a current $`\vec{J}_b`$ inside the block and a surface current $`\vec{K}_b`$ on its surface. Since $`\vec{J}_b = \nabla\times\vec{M}`$, we get $`\nabla\cdot\vec{J}_b = 0`$, as a steady current should.

## 6. Example: uniformly magnetized sphere

**Problem.** A sphere of radius $`R`$ has uniform magnetization $`\vec{M} = M\hat{z}`$. Find its field.

The bound currents are:

```math
\vec{J}_b = \nabla\times\vec{M} = 0, \qquad \vec{K}_b = \vec{M}\times\hat{n} = \vec{M}\times\hat{r} = M\,\hat{z}\times\hat{r} = M\sin\theta\,\hat{\phi}
```

Recall the spinning spherical shell with uniform surface charge $`\sigma`$ (Chapter 5, Section 13). Its surface current is:

```math
\vec{K} = \sigma\vec{v} = \sigma\omega R\sin\theta\,\hat{\phi}
```

This has the same form as $`\vec{K}_b`$ with $`\sigma\omega R \to M`$. So the field of a uniformly magnetized sphere is the field of the spinning shell with $`\sigma\omega R \to M`$.

- **Inside**, the field is uniform:

```math
\vec{B} = \tfrac{2}{3}\mu_0\vec{M}
```

- **Outside**, $`\vec{B}`$ is the field of a point dipole with:

```math
\vec{m} = \tfrac{4}{3}\pi R^3\,\vec{M}
```

## 7. B inside matter

The results above used the $`\vec{B}`$ field of a point dipole. Close up, the field of a real, physical dipole differs from that of a point dipole. But one can show that these near-field effects do not change the macroscopic $`\vec{B}`$ field found above. The proof uses the same method as for the macroscopic $`\vec{E}`$ field in Chapter 4.

## 8. The auxiliary field H

Split the current into a "bound" part and a "free" part:

```math
\vec{J} = \vec{J}_b + \vec{J}_f
```

Ampère's law then reads:

```math
\frac{1}{\mu_0}\nabla\times\vec{B} = \vec{J} = \vec{J}_b + \vec{J}_f = \nabla\times\vec{M} + \vec{J}_f \quad\Longrightarrow\quad \nabla\times\left(\frac{\vec{B}}{\mu_0} - \vec{M}\right) = \vec{J}_f
```

Define the **auxiliary field** $`\vec{H}`$:

```math
\vec{H} \equiv \frac{1}{\mu_0}\vec{B} - \vec{M}
```

Then Ampère's law for $`\vec{H}`$ involves only the free current. In integral form (right-hand rule for the loop direction):

```math
\nabla\times\vec{H} = \vec{J}_f \qquad\qquad \oint_C \vec{H}\cdot d\vec{l} = I_{f,\text{enc}}
```

$`\vec{H}`$ is the magnetic analog of $`\vec{D}`$. Note that its divergence is not zero in general:

```math
\nabla\cdot\vec{H} = \frac{1}{\mu_0}\nabla\cdot\vec{B} - \nabla\cdot\vec{M} = -\nabla\cdot\vec{M} \qquad \text{since}\quad \nabla\cdot\vec{B} = 0
```

### Example: long copper rod

**Problem.** A long copper rod of radius $`R`$ carries a free current $`I`$, spread uniformly over its cross-section. Find $`\vec{H}`$.

The current $`I`$ creates a $`\vec{B}`$ field in the $`\hat{\phi}`$ direction. Copper is diamagnetic, so this sets up bound current loops, and $`\vec{M}`$ points in the $`-\hat{\phi}`$ direction inside the copper. These loops add up to a bound volume current $`\vec{J}_b`$ inside the rod and a bound surface current $`\vec{K}_b`$ along its surface.

We do not need $`\vec{M}`$ to find $`\vec{H}`$. By symmetry, $`\vec{H} = H(s)\,\hat{\phi}`$. Take the Ampèrian loop to be a circle of radius $`s`$ about the $`z`$-axis:

```math
2\pi s\,H(s) = I_{f,\text{enc}} = \begin{cases} I\,\dfrac{s^2}{R^2} & s < R \\[2mm] I & s > R \end{cases}
```

```math
H(s) = \begin{cases} \dfrac{Is}{2\pi R^2} & s < R \\[2mm] \dfrac{I}{2\pi s} & s > R \end{cases}
```

### Boundary conditions

From the divergence and curl of $`\vec{H}`$, the same steps as for $`\vec{B}`$ (Chapter 5, Section 16) give:

```math
\nabla\cdot\vec{H} = -\nabla\cdot\vec{M} \quad\Longrightarrow\quad H^{\perp}_{\text{above}} - H^{\perp}_{\text{below}} = -\left(M^{\perp}_{\text{above}} - M^{\perp}_{\text{below}}\right)
```

```math
\nabla\times\vec{H} = \vec{J}_f \quad\Longrightarrow\quad \vec{H}^{\parallel}_{\text{above}} - \vec{H}^{\parallel}_{\text{below}} = \vec{K}_f\times\hat{n}
```

**Caution.** If $`\vec{J}_f = 0`$ everywhere, you cannot conclude $`\vec{H} = 0`$ unless symmetry leads to this. What you can say is that $`\nabla\times\vec{H} = 0`$, so $`\vec{H} = -\nabla W`$ for some scalar $`W`$ (Section 11).

## 9. Linear media

In most materials, $`\vec{M}`$ is proportional to $`\vec{B}`$, as long as $`\vec{B}`$ is not too large. In such "linear" media, the customary definition is:

```math
\vec{M} = \chi_m\vec{H}
```

The constant $`\chi_m`$ is the **magnetic susceptibility**. It has no units.

- $`\chi_m > 0`$: paramagnet
- $`\chi_m < 0`$: diamagnet

| Material | $`\chi_m`$ |
| --- | --- |
| Gold | $`-3.4\times 10^{-5}`$ |
| Silver | $`-2.4\times 10^{-5}`$ |
| Copper | $`-9.7\times 10^{-6}`$ |
| Water | $`-9.0\times 10^{-6}`$ |
| Hydrogen | $`-2.2\times 10^{-9}`$ |
| Oxygen | $`1.9\times 10^{-6}`$ |
| Sodium | $`8.5\times 10^{-6}`$ |
| Aluminum | $`2.1\times 10^{-5}`$ |

For comparison, here are some rough values for ferromagnets: iron $`\sim 10^5`$, cobalt $`\sim 10^5`$, nickel $`\sim 10^4`$. Ferromagnets are not linear (Section 10), so these are only rough sizes.

**Permeability.** From the definition of $`\vec{H}`$:

```math
\vec{H} \equiv \frac{1}{\mu_0}\vec{B} - \vec{M} \quad\Longrightarrow\quad \vec{B} = \mu_0(\vec{H} + \vec{M}) = \mu_0(1+\chi_m)\,\vec{H}
```

So $`\vec{B} = \mu\vec{H}`$, where $`\mu`$ is the **permeability** of the material and $`\mu_r`$ is the **relative permeability**:

```math
\mu = \mu_0(1+\chi_m) \qquad\qquad \mu_r = \frac{\mu}{\mu_0} = 1+\chi_m
```

**Bound current.** If $`\chi_m`$ is constant (a homogeneous material):

```math
\vec{J}_b = \nabla\times\vec{M} = \chi_m\nabla\times\vec{H} = \chi_m\vec{J}_f
```

So unless free current flows through the material, all the bound current in a homogeneous linear material is on its surface.

### Example: solenoid filled with a linear material

**Problem.** An infinite solenoid of radius $`R`$ has $`n`$ turns per unit length and carries current $`I`$. It is filled with a linear material of susceptibility $`\chi_m`$. Find $`\vec{H}`$, $`\vec{B}`$, $`\vec{M}`$ and the bound currents.

Find $`\vec{H}`$ first, using symmetry and Ampère's law, $`\oint\vec{H}\cdot d\vec{l} = I_{f,\text{enc}}`$. This is the same calculation as for $`\vec{B}`$ in an empty solenoid, without the $`\mu_0`$:

```math
\vec{H} = \begin{cases} nI\,\hat{z} & \text{inside} \\ 0 & \text{outside} \end{cases} \qquad\Longrightarrow\qquad \vec{B} = \begin{cases} \mu_0(1+\chi_m)\,nI\,\hat{z} & \text{inside} \\ 0 & \text{outside} \end{cases}
```

The magnetization is nonzero only inside:

```math
\vec{M} = \chi_m nI\,\hat{z} \quad (\text{inside})
```

The bound currents are:

```math
\vec{J}_b = \nabla\times\vec{M} = 0, \qquad \vec{K}_b = \vec{M}\times\hat{n} = \vec{M}\times\hat{s}\,\Big|_{s=R} = \chi_m nI\,\hat{z}\times\hat{s} = \chi_m nI\,\hat{\phi}
```

For a paramagnet ($`\chi_m > 0`$), $`\vec{K}_b`$ flows the same way as the free current in the windings and makes the field stronger. For a diamagnet it flows the other way.

## 10. Ferromagnetism

In ferromagnetic materials, strong interactions between dipoles make them point in the same direction. The dipoles line up in patches called **domains**. Different domains point in different directions, so their fields cancel overall.

An external field $`\vec{B}_{\text{ext}}`$ makes all the domains line up with $`\vec{B}_{\text{ext}}`$. This alignment stays after $`\vec{B}_{\text{ext}}`$ is removed, which gives a **permanent magnet**.

Ferromagnetism occurs in iron, nickel and cobalt (the common ones), and in some rare materials such as gadolinium.

**Why it happens.**

- The ordinary magnetic dipole-dipole interaction tends to make neighboring dipoles antiparallel. So it cannot explain ferromagnetism.
- The cause is the **exchange interaction**, a quantum effect. When the orbitals of unpaired electrons overlap, the charge distributions sit farther apart if the spins are parallel. This lowers the electrostatic energy.
- Ferromagnetism happens when the exchange interaction is stronger than the dipole-dipole interaction.

**Unpaired electrons.** By Hund's rule, electrons fill the orbitals of a subshell one by one before pairing up. In the 3d subshell, iron ($`Z = 26`$) has 4 unpaired electrons, cobalt ($`Z = 27`$) has 3, and nickel ($`Z = 28`$) has 2. Copper ($`Z = 29`$) has a full 3d subshell and is diamagnetic. Unpaired electrons give ferromagnetism only if they cooperate (line up).

### Hysteresis loop

Wrap wire around a ferromagnetic material to make a solenoid, and assume $`\vec{M} = 0`$ at the start. Then:

1. As the current $`I`$ increases, $`M`$ increases until it **saturates** (all dipoles aligned).
2. Gradually reduce $`I`$ to zero. Some magnetization remains: the material is now a permanent magnet.
3. Reverse the current and increase its size. $`M`$ decreases, then flips direction, until it saturates the other way.
4. Reduce $`I`$ back to zero. Magnetization in the opposite direction remains.
5. Increase $`I`$ again. $`M`$ decreases, flips, and returns to saturation in the first direction.

Apart from the starting segment, $`M`$ follows a closed loop that does not retrace itself. This is the **hysteresis loop**. The value of $`M`$ depends on the history of the material, not just on the current $`I`$.

The loop is usually plotted as $`B`$ against $`H`$. Here $`H = nI`$, and $`B = \mu_0(H + M) \approx \mu_0 M`$, since $`M`$ is huge compared to $`H`$.

### Curie point

Above a certain temperature, ferromagnetism suddenly disappears (a phase transition) and the material becomes paramagnetic. This temperature is the **Curie point**:

| Material | Curie point |
| --- | --- |
| Cobalt | 1130 °C |
| Iron | 770 °C |
| Nickel | 358 °C |

## 11. Example: magnetic scalar potential

If $`\vec{J}_f = 0`$ everywhere, then $`\nabla\times\vec{H} = 0`$. So we can write $`\vec{H} = -\nabla W`$, where $`W`$ is a (pseudo)scalar potential. Since $`\nabla\cdot\vec{H} = -\nabla\cdot\vec{M}`$:

```math
\nabla^2 W = \nabla\cdot\vec{M}
```

This is a Poisson equation with source $`\nabla\cdot\vec{M}`$.

**Problem.** Use $`W`$ to find the field of a uniformly magnetized sphere of radius $`R`$, with $`\vec{M} = M\hat{z}`$ inside.

**Step 1: Laplace's equation.** $`\nabla\cdot\vec{M} = 0`$ inside the sphere and outside it, so $`\nabla^2 W = 0`$ for both $`r < R`$ and $`r > R`$. The source sits only on the surface.

**Step 2: boundary conditions at $`r = R`$.** $`W`$ is continuous:

```math
W_{\text{in}}(R) = W_{\text{out}}(R)
```

The jump in $`H^\perp`$ (Section 8) gives:

```math
H^{\perp}_{\text{above}} - H^{\perp}_{\text{below}} = -\frac{\partial W_{\text{out}}}{\partial r}\bigg|_{r=R} + \frac{\partial W_{\text{in}}}{\partial r}\bigg|_{r=R} = -M^{\perp}_{\text{above}} + M^{\perp}_{\text{below}} = \vec{M}_{\text{in}}\cdot\hat{r} = M\,\hat{z}\cdot\hat{r} = M\cos\theta
```

**Step 3: expand in Legendre polynomials.** The solutions that stay finite at $`r = 0`$ and $`r \to \infty`$ are:

```math
W_{\text{in}}(r,\theta) = \sum_{l=0}^{\infty} A_l\,r^l\,P_l(\cos\theta) \quad (r<R), \qquad W_{\text{out}}(r,\theta) = \sum_{l=0}^{\infty} B_l\,r^{-(l+1)}\,P_l(\cos\theta) \quad (r>R)
```

The boundary conditions become, with $`\cos\theta = P_1(\cos\theta)`$:

```math
W_{\text{in}}(R,\theta) = W_{\text{out}}(R,\theta), \qquad \frac{\partial W_{\text{in}}}{\partial r}(R,\theta) - \frac{\partial W_{\text{out}}}{\partial r}(R,\theta) = M\,P_1(\cos\theta)
```

**Step 4: match term by term.** Continuity gives:

```math
A_l R^l = B_l R^{-(l+1)} \quad\Longrightarrow\quad B_l = A_l R^{2l+1}
```

The derivative condition gives:

```math
l A_l R^{l-1} + (l+1)B_l R^{-(l+2)} = M\,\delta_{l1} \quad\Longrightarrow\quad (2l+1)A_l R^{l-1} = M\,\delta_{l1} \quad\Longrightarrow\quad A_l = \frac{M}{(2l+1)R^{l-1}}\,\delta_{l1}
```

So only $`l = 1`$ survives ($`A_l = B_l = 0`$ for $`l \neq 1`$):

```math
A_1 = \tfrac{1}{3}M, \qquad B_1 = \tfrac{1}{3}MR^3
```

**Result.**

```math
W_{\text{in}}(r,\theta) = \frac{r}{3}M\cos\theta = \frac{1}{3}Mz, \qquad W_{\text{out}}(r,\theta) = \frac{1}{3}MR^3\,\frac{\cos\theta}{r^2}
```

Inside the sphere:

```math
\vec{H}_{\text{in}} = -\nabla W_{\text{in}} = -\tfrac{1}{3}M\,\hat{z} = -\tfrac{1}{3}\vec{M}, \qquad \vec{B}_{\text{in}} = \mu_0(\vec{H}_{\text{in}} + \vec{M}) = \tfrac{2}{3}\mu_0\vec{M}
```

This matches Section 6. Outside, $`W_{\text{out}} = m\cos\theta/(4\pi r^2)`$ with $`m = \frac{4}{3}\pi R^3 M`$, which is the potential of a point dipole, as found there too.

## 12. Interaction energy of two dipoles

The energy of a dipole $`\vec{m}`$ in a field $`\vec{B}`$ is $`U = -\vec{m}\cdot\vec{B}`$. We get this by building the final setup in steps and adding up the work.

**Setup.** Put dipole $`\vec{m}_1`$ at the origin. Choose axes so that $`\vec{m}_2`$ sits on the $`z`$-axis and $`\vec{m}_1`$ lies in the $`xz`$-plane:

```math
\vec{m}_1 = m_1\left(\cos\theta\,\hat{z} + \sin\theta\,\hat{x}\right)
```

**Field of $`\vec{m}_1`$ on the $`z`$-axis.** The dipole field is:

```math
\vec{B} = \frac{\mu_0}{4\pi r^3}\left(3(\vec{m}_1\cdot\hat{r})\hat{r} - \vec{m}_1\right)
```

On the $`z`$-axis, $`\hat{r} = \hat{z}`$ and $`r = z`$:

```math
\vec{B}(z\hat{z}) = \frac{\mu_0 m_1}{4\pi z^3}\left(2\cos\theta\,\hat{z} - \sin\theta\,\hat{x}\right)
```

The direction $`\hat{B}`$ is the same all along the $`z`$-axis. Only the size changes.

**Step 1: rotate $`\vec{m}_2`$ while it is far away.** Point $`\vec{m}_2`$ along $`\hat{y}\times\hat{B}`$, which is perpendicular to $`\vec{B}`$. Using $`\hat{y}\times\hat{z} = \hat{x}`$ and $`\hat{y}\times\hat{x} = -\hat{z}`$, and keeping $`|\vec{m}_2'| = |\vec{m}_2|`$:

```math
\vec{m}_2' = m_2\,(\hat{y}\times\hat{B}) = \frac{m_2}{\sqrt{1+3\cos^2\theta}}\,\hat{y}\times\left(2\cos\theta\,\hat{z} - \sin\theta\,\hat{x}\right) = \frac{m_2\left(\sin\theta\,\hat{z} + 2\cos\theta\,\hat{x}\right)}{\sqrt{1+3\cos^2\theta}}
```

This rotation takes no work, since $`\vec{B} = 0`$ far away.

**Step 2: bring $`\vec{m}_2'`$ in along the $`z`$-axis** from far away to distance $`r`$. The work is $`\int\vec{F}\cdot d\vec{l} = \int F_z\,dz`$, with:

```math
F_z = \frac{\partial}{\partial z}\left(\vec{m}_2'\cdot\vec{B}\right) = 0 \qquad \text{since}\quad \vec{m}_2'\perp\vec{B}
```

This assumes the direction of $`\vec{m}_2'`$ is held fixed. There is a torque on $`\vec{m}_2'`$, but if its direction is held fixed, no work is done. So far, no work has been done.

**Step 3: rotate to the final direction.** Let $`\psi`$ be the angle the final $`\vec{m}_2`$ makes with $`\hat{B}`$. First rotate the dipole about $`-\hat{y}`$ until it makes angle $`\psi`$ with $`\hat{B}`$. This takes work, because of the torque $`\vec{m}_2\times\vec{B}`$. Then rotate it about $`\hat{B}`$ into its final position. There is no torque about $`\hat{B}`$, so this takes no work.

**The work.** Let $`\alpha`$ be the angle between the dipole and $`\hat{B}`$, so $`\alpha`$ goes from $`\pi/2`$ to $`\psi`$. To rotate the dipole slowly, you must exert the opposite of the magnetic torque, $`\vec{N}_{\text{you}} = -\vec{m}_2\times\vec{B}`$. The rotation is about $`-\hat{y}`$ and turns the dipole toward $`\hat{B}`$, so the rotation angle is $`d\phi = -d\alpha`$. The work you do is:

```math
W = \int_{\pi/2}^{\psi}(-\vec{m}_2\times\vec{B})\cdot(-\hat{y})\,(-d\alpha) = \int_{\pi/2}^{\psi} m_2 B\sin\alpha\,d\alpha = m_2 B\left[-\cos\alpha\right]_{\pi/2}^{\psi} = -m_2 B\cos\psi = -\vec{m}_2\cdot\vec{B}
```

There are no currents other than those inside the dipoles, so $`\nabla\times\vec{B} = 0`$ where we moved $`\vec{m}_2`$. So the work does not depend on the path. Here $`\vec{B}`$ is the field of the dipole $`\vec{m}_1`$. But by superposition the result holds for any $`\vec{B}`$: there are no monopoles, so any $`\vec{B}`$ can be built from dipoles.

**Energy of two dipoles.** With $`U = -\vec{m}\cdot\vec{B}`$:

```math
U = -\vec{m}_2\cdot\frac{\mu_0}{4\pi r^3}\left(3(\vec{m}_1\cdot\hat{r})\hat{r} - \vec{m}_1\right) = \frac{\mu_0}{4\pi r^3}\left(\vec{m}_1\cdot\vec{m}_2 - 3(\vec{m}_1\cdot\hat{r})(\vec{m}_2\cdot\hat{r})\right)
```

**Alternative.** Start with $`\vec{m}_2`$ already in its final direction, at $`z \to \infty`$. The force you must exert is $`\vec{F}_{\text{you}} = -\vec{F}_{\text{mag}} = -\nabla(\vec{m}_2\cdot\vec{B}_1)`$. The work to bring $`\vec{m}_2`$ in along the $`z`$-axis is:

```math
W = \int_{\infty}^{r}\vec{F}_{\text{you}}\cdot d\vec{l} = -\int_{\infty}^{r} dz\,\frac{\partial}{\partial z}\left(\vec{m}_2\cdot\vec{B}_1(z)\right) = \left[\vec{m}_2\cdot\vec{B}_1\right]_{r}^{\infty} = -\vec{m}_2\cdot\vec{B}_1(r\hat{z})
```

**Where does the energy come from?** Magnetic forces do no work in total. $`\vec{B}`$ does the work here, but it "steals" the energy from the electric effect needed to keep $`\vec{m}_1`$ and $`\vec{m}_2`$ fixed in size. As the dipoles move in a changing $`\vec{B}`$ field, an induced dipole moment tends to reduce $`m_1`$ and $`m_2`$. This must be offset by an electric effect that keeps their sizes fixed.
