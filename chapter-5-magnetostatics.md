# Chapter 5: Magnetostatics

**Contents**

1. [Magnets and moving charges](#1-magnets-and-moving-charges)
2. [The Lorentz force law](#2-the-lorentz-force-law)
3. [Example: charged particle in a uniform B field](#3-example-charged-particle-in-a-uniform-b-field)
4. [Example: crossed E and B fields (cycloid)](#4-example-crossed-e-and-b-fields-cycloid)
5. [Magnetic forces do no work](#5-magnetic-forces-do-no-work)
6. [Currents](#6-currents)
7. [Example: a loop holding up a mass](#7-example-a-loop-holding-up-a-mass)
8. [Volume and surface currents](#8-volume-and-surface-currents)
9. [The Biot-Savart law](#9-the-biot-savart-law)
10. [Divergence and curl of B](#10-divergence-and-curl-of-b)
11. [Applying Ampère's law](#11-applying-ampères-law)
12. [The magnetic vector potential](#12-the-magnetic-vector-potential)
13. [Example: rotating shell of charge](#13-example-rotating-shell-of-charge)
14. [Example: A for an infinite solenoid](#14-example-a-for-an-infinite-solenoid)
15. [Summary: how J, A and B are related](#15-summary-how-j-a-and-b-are-related)
16. [Boundary conditions at a surface current](#16-boundary-conditions-at-a-surface-current)
17. [Multipole expansion and the magnetic dipole](#17-multipole-expansion-and-the-magnetic-dipole)

---

## 1. Magnets and moving charges

Magnetism was first observed about 2500 years ago in Asia Minor. Magnets attract and repel each other, which suggests an analogy with electrostatics:

- Magnets have north and south "poles".
- Opposite poles attract, and like poles repel.

The analogy breaks in one key way: an isolated magnetic pole has never been observed. Poles always come in north-south pairs. If you break a bar magnet in two, you get two smaller bar magnets, each with its own north and south pole.

**Moving charge.** Oersted found the link between magnetism and moving charge in 1820. During a class demonstration, a current-carrying wire deflected a compass needle. A compass near such a wire points along circles around the wire.

**Force between currents.** Parallel currents attract, and anti-parallel currents repel. This is not an electric force. The wires are neutral, and a current-carrying wire has no effect on a stationary charge nearby.

So the force between currents is a **magnetic force**. Moving charge creates a **magnetic field** $`\vec{B}(\vec{r},t)`$:

- Its units are tesla (T).
- Its direction is the direction a compass points.
- The field of a current in a wire circles the wire in a right-hand sense: point your thumb along the current, and your fingers curl along $`\vec{B}`$.

## 2. The Lorentz force law

Take two parallel currents $`I_1`$ and $`I_2`$ pointing up the page, with $`I_1`$ on the left. The field $`\vec{B}_1`$ of $`I_1`$ circles $`I_1`$, so at $`I_2`$ it points into the page. The charges in $`I_2`$ move up with velocity $`\vec{v}`$, and the observed force on them points left, toward $`I_1`$.

How do we get that attraction from $`\vec{B}_1`$? A cross product gives the right direction: up $`\times`$ into the page $`=`$ left. This is the **Lorentz force law**:

```math
\vec{F}_{\text{mag}} = q\,\vec{v}\times\vec{B}
```

This is the magnetic force on a charge $`q`$ moving with velocity $`\vec{v}`$ in a field $`\vec{B}`$. $`\vec{F}`$ and $`\vec{v}`$ are ordinary vectors, so $`\vec{B}`$ must be an **axial vector**. It behaves differently from $`\vec{E}`$ under reflections (Section 11).

If there is an electric field too, the total force is:

```math
\vec{F} = q\left(\vec{E} + \vec{v}\times\vec{B}\right)
```

## 3. Example: charged particle in a uniform B field

**Problem.** A particle of charge $`q`$ and mass $`m`$ moves in a uniform field $`\vec{B} = B\hat{z}`$. At $`t = 0`$ its velocity is $`\vec{v}(0)`$. Find the motion.

Split the velocity into parts parallel and perpendicular to $`\vec{B}`$:

```math
\vec{v}(0) = \vec{v}_\perp(0) + \vec{v}_\parallel(0), \qquad \vec{v}_\parallel(0) = v_\parallel\hat{z}, \qquad \vec{v}_\perp(0) = v_x(0)\hat{x} + v_y(0)\hat{y}
```

The force at $`t = 0`$ is:

```math
\vec{F}_{\text{mag}} = q\,\vec{v}(0)\times\vec{B} = q\,\vec{v}_\perp(0)\times\vec{B} \qquad \text{since}\quad \vec{v}_\parallel(0)\times\vec{B} = 0
```

This gives two independent motions:

- **Along $`z`$:** there is no force in this direction, so the particle moves uniformly with speed $`v_\parallel`$.
- **In the $`xy`$-plane:** the acceleration is perpendicular to both the velocity and $`\vec{B}`$, so the particle moves in a circle around the $`\vec{B}`$ lines.

The magnetic force supplies the centripetal force. With $`R`$ the radius of the circle:

```math
|q|\,v_\perp B = \frac{m v_\perp^2}{R} \quad\Longrightarrow\quad R = \frac{m v_\perp}{|q|B}
```

The angular frequency of the circle is the **cyclotron frequency**:

```math
\omega = \frac{v_\perp}{R} = \frac{|q|B}{m}
```

This does not depend on the speed. Faster particles move in bigger circles, and every circle takes the same time.

Together, the two motions make a **helix** around the $`\vec{B}`$ lines. A positive charge circles in the left-handed sense: point your left thumb along $`\vec{B}`$, and your fingers show the rotation.

## 4. Example: crossed E and B fields (cycloid)

**Problem.** A particle of charge $`Q`$ and mass $`m`$ starts from rest at the origin in uniform fields $`\vec{B} = B\hat{x}`$ and $`\vec{E} = E\hat{z}`$. Find its path.

**Step 1: the force.** There is no force in the $`\hat{x}`$ direction, so $`v_x`$ stays $`0`$. The path is $`(0, y(t), z(t))`$ with velocity $`(0, \dot{y}, \dot{z})`$. Using $`\hat{y}\times\hat{x} = -\hat{z}`$ and $`\hat{z}\times\hat{x} = \hat{y}`$:

```math
\vec{v}\times\vec{B} = \left(\dot{y}\,\hat{y} + \dot{z}\,\hat{z}\right)\times B\,\hat{x} = -\dot{y}B\,\hat{z} + \dot{z}B\,\hat{y}
```

```math
\vec{F} = Q\left(E\,\hat{z} + B\dot{z}\,\hat{y} - B\dot{y}\,\hat{z}\right)
```

**Step 2: Newton's second law.**

```math
m\left(\ddot{y}\,\hat{y} + \ddot{z}\,\hat{z}\right) = Q\left(B\dot{z}\,\hat{y} + (E - B\dot{y})\,\hat{z}\right)
```

In components, $`QB\dot{z} = m\ddot{y}`$ and $`QE - QB\dot{y} = m\ddot{z}`$. Define $`\omega = QB/m`$. Then:

```math
\ddot{y} = \omega\dot{z}, \qquad \ddot{z} = \omega\left(\frac{E}{B} - \dot{y}\right)
```

**Step 3: get one equation.** Take the time derivative of the first equation, then use the second:

```math
\frac{d^3y}{dt^3} = \omega\ddot{z} = \omega^2\left(\frac{E}{B} - \dot{y}\right)
```

Define $`g = \dot{y} - E/B`$. Then this is a harmonic oscillator equation:

```math
\ddot{g} + \omega^2 g = 0 \quad\Longrightarrow\quad g = \alpha_1\cos\omega t + \alpha_2\sin\omega t
```

**Step 4: integrate.** So $`\dot{y} = \alpha_1\cos\omega t + \alpha_2\sin\omega t + E/B`$. Integrating, and renaming the constants $`C_1 = -\alpha_2/\omega`$ and $`C_2 = \alpha_1/\omega`$:

```math
y(t) = C_1\cos\omega t + C_2\sin\omega t + \frac{E}{B}t + C_3
```

For $`z`$, use $`\omega\dot{z} = \ddot{y}`$:

```math
\omega\dot{z} = \ddot{y} = -\omega^2 C_1\cos\omega t - \omega^2 C_2\sin\omega t \quad\Longrightarrow\quad z(t) = C_2\cos\omega t - C_1\sin\omega t + C_4
```

**Step 5: initial conditions.** The particle starts from rest at the origin:

- $`\dot{z}(0) = 0`$ gives $`-\omega C_1 = 0`$, so $`C_1 = 0`$.
- $`\dot{y}(0) = 0`$ gives $`\omega C_2 + E/B = 0`$, so $`C_2 = -E/(\omega B)`$.
- $`y(0) = 0`$ gives $`C_1 + C_3 = 0`$, so $`C_3 = 0`$.
- $`z(0) = 0`$ gives $`C_2 + C_4 = 0`$, so $`C_4 = E/(\omega B)`$.

```math
y(t) = \frac{E}{\omega B}\left(\omega t - \sin\omega t\right), \qquad z(t) = \frac{E}{\omega B}\left(1 - \cos\omega t\right)
```

**Step 6: the shape of the path.** Let $`R = E/(\omega B)`$. Then $`y - R\omega t = -R\sin\omega t`$ and $`z - R = -R\cos\omega t`$. Squaring and adding, and using $`\sin^2 + \cos^2 = 1`$:

```math
(y - R\omega t)^2 + (z - R)^2 = R^2
```

This is a circle of radius $`R`$ with center $`(0, R\omega t, R)`$. The center moves in the $`y`$-direction at the uniform speed $`R\omega = E/B`$. The particle moves like a point on the rim of a rolling wheel. This path is a **cycloid**.

## 5. Magnetic forces do no work

If a charge $`Q`$ moves by $`d\vec{l} = (d\vec{l}/dt)\,dt = \vec{v}\,dt`$, the work done by the magnetic force is:

```math
dW_{\text{mag}} = \vec{F}_{\text{mag}}\cdot d\vec{l} = Q\left(\vec{v}\times\vec{B}\right)\cdot\vec{v}\,dt = 0
```

This is zero because $`\vec{v}\times\vec{B}`$ is perpendicular to $`\vec{v}`$. A magnetic force can change a particle's direction, but not its speed.

## 6. Currents

Current is the charge per unit time passing a given point. The unit is the ampere: $`1\ \text{A} = 1\ \text{C/s}`$. Electrons have negative charge, so they flow opposite to the direction of the current.

Take a line charge $`\lambda`$ moving down a wire with speed $`v`$. During a time $`dt`$, the charge in a length $`v\,dt`$ passes a given point, so the charge passing is $`\lambda v\,dt`$. So:

```math
I = \lambda v \qquad \left(\text{units: }\frac{\text{C}}{\text{m}}\cdot\frac{\text{m}}{\text{s}} = \frac{\text{C}}{\text{s}}\right)
```

To show its direction, write the current as a vector, $`\vec{I} = \lambda\vec{v}`$.

**Force on a wire.** The charge in a short piece of wire is $`dq = \lambda\,dl`$, so the force on a segment is:

```math
\vec{F}_{\text{mag}} = \int\left(\vec{v}\times\vec{B}\right)dq = \int\left(\vec{v}\times\vec{B}\right)\lambda\,dl = \int\left(\vec{I}\times\vec{B}\right)dl = \int I\,d\vec{l}\times\vec{B}
```

The last step works because $`\vec{I}`$ and $`d\vec{l}`$ point in the same direction.

## 7. Example: a loop holding up a mass

**Setup.** A rectangular loop carrying current $`I`$ hangs vertically and supports a mass $`m`$. Its upper edge, of width $`a`$, sits in a uniform field $`\vec{B}`$ pointing out of the page. The current in the upper edge flows to the left.

**Balance.** The forces are:

- Gravity: $`mg`$, downward.
- Magnetic force on the upper edge: $`IaB`$, upward (left $`\times`$ out of the page $`=`$ up).
- Magnetic forces on the vertical segments: these cancel.

For balance, $`mg = IaB`$, so the current needed to float the loop is:

```math
I_0 = \frac{mg}{Ba}
```

If we increase the current, the loop rises.

**Who does the work?** A rising loop means work is being done, but we know the magnetic field does no work (Section 5). The work comes from the **battery** that produces the current. The magnetic field only redirects this work.

Here is how. Treat the current as a line charge $`\lambda`$ moving horizontally with speed $`w`$, so $`I = \lambda w`$. The magnetic force on the upper edge has size $`\lambda waB`$, so the net vertical force on the loop is:

```math
F_{\text{net}} = \lambda w a B - mg = (I - I_0)\,aB
```

Now let the loop move up with speed $`u`$. Each charge carrier then has two velocity parts: $`w`$ horizontally and $`u`$ upward. Its velocity tilts, so the magnetic force $`\vec{F}_{\text{mag}} = q(\vec{v}\times\vec{B})`$, which is perpendicular to $`\vec{v}`$, tilts too:

- Vertical part: size $`qwB`$, upward. It lifts the loop.
- Horizontal part: size $`quB`$, pointing backward against $`w`$. It opposes the current.

By similar triangles:

```math
\frac{F_{\text{vert}}}{F_{\text{hor}}} = \frac{w}{u}
```

Summed over the upper edge, $`F_{\text{vert}} = \lambda waB = IaB`$. The vertical part does work at the rate:

```math
P_{\text{vert}} = F_{\text{vert}}\,u
```

The horizontal part takes energy from the moving charges at the rate:

```math
P_{\text{hor}} = w\,F_{\text{hor}} = w\left(\frac{u}{w}F_{\text{vert}}\right) = u\,F_{\text{vert}} = P_{\text{vert}}
```

The two rates are equal, so the magnetic force does zero total work. To keep the current going, the battery must do work at the rate $`P_{\text{hor}}`$ to overcome the backward force. The field passes this work on to the vertical motion, where it lifts the mass and speeds up the loop: $`P_{\text{vert}} = mgu + F_{\text{net}}\,u`$.

## 8. Volume and surface currents

Current doesn't have to run along a thin wire.

- **Volume current density $`\vec{J}`$:** current per unit area. The current through a surface is $`I = \int\vec{J}\cdot d\vec{a}`$ over that surface. If a charge density $`\rho`$ moves together with velocity $`\vec{v}`$, then $`\vec{J} = \rho\vec{v}`$.
- **Surface current density $`\vec{K}`$:** current per unit width, like a current flowing in a ribbon. If a uniform surface charge $`\sigma`$ on an infinite plane moves with velocity $`\vec{v}`$ tangent to the plane, then $`\vec{K} = \sigma\vec{v}`$.

The magnetic force on a volume current is:

```math
\vec{F}_{\text{mag}} = \int d^3r\;\vec{J}(\vec{r})\times\vec{B}(\vec{r})
```

**Example.** A current $`I`$ is spread over a wire of circular cross section with radius $`a`$, and the wire runs along $`z`$.

If the current is uniform, then:

```math
\vec{J} = \frac{I}{\pi a^2}\,\hat{z}
```

If instead the current density is proportional to the distance $`s`$ from the axis, $`J = ks`$, then the total current is:

```math
I = \int_0^{2\pi}d\phi\int_0^a s\,ds\,(ks) = 2\pi k\left(\frac{a^3}{3}\right)
```

### The continuity equation

The continuity equation says that charge is conserved. The current flowing out of a closed surface $`S`$ around a volume $`\mathcal{V}`$ is, by the divergence theorem:

```math
\oint_S\vec{J}\cdot d\vec{a} = \int_{\mathcal{V}}\nabla\cdot\vec{J}\,d^3r
```

As current flows out, the charge inside must decrease:

```math
\oint_S\vec{J}\cdot d\vec{a} = -\frac{\partial Q_{\text{enc}}}{\partial t} = \int_{\mathcal{V}}\left(-\frac{\partial\rho}{\partial t}\right)d^3r
```

This is true for any volume, so the two integrands must be equal:

```math
\nabla\cdot\vec{J} = -\frac{\partial\rho}{\partial t}
```

## 9. The Biot-Savart law

A steady current produces a static $`\vec{B}`$ field, given by the **Biot-Savart law**. Here $`\vec{r}`$ is the point where we want the field, $`\vec{r}\,'`$ runs along the wire, and $`d\vec{l}\,'`$ is a small length of wire at $`\vec{r}\,'`$:

```math
\vec{B}(\vec{r}) = \frac{\mu_0}{4\pi}\int\frac{\vec{I}\times\widehat{(\vec{r}-\vec{r}\,')}}{|\vec{r}-\vec{r}\,'|^2}\,dl'
```

The constant is the **permeability of free space**:

```math
\mu_0 \equiv 4\pi\times 10^{-7}\ \text{N/A}^2
```

Biot-Savart plays the same role for magnetostatics that Coulomb's law plays for electrostatics. It holds only for steady currents.

### Example: straight steady current

**Problem.** Find $`\vec{B}`$ from an infinite straight current $`I`$ along the $`z`$-axis, at a distance $`s`$ from the wire.

Put the field point on the $`y`$-axis, $`\vec{r} = s\hat{y}`$. A point on the wire is $`\vec{r}\,' = z'\hat{z}`$, so:

```math
\vec{r}-\vec{r}\,' = -z'\hat{z} + s\hat{y}, \qquad d\vec{l}\,' = dz'\,\hat{z}, \qquad |\vec{r}-\vec{r}\,'| = \sqrt{z'^2+s^2}
```

Write the unit vector over the distance squared as $`(\vec{r}-\vec{r}\,')/|\vec{r}-\vec{r}\,'|^3`$. Then:

```math
\vec{B}(\vec{r}) = \frac{\mu_0 I}{4\pi}\int_{-\infty}^{\infty}dz'\,\frac{\hat{z}\times\left(-z'\hat{z} + s\hat{y}\right)}{\left(\sqrt{z'^2+s^2}\right)^3}
```

Since $`\hat{z}\times\hat{z} = 0`$ and $`\hat{z}\times\hat{y} = -\hat{x}`$:

```math
\vec{B}(\vec{r}) = -\frac{\mu_0 I}{4\pi}\hat{x}\int_{-\infty}^{\infty}dz'\,\frac{s}{\left(z'^2+s^2\right)^{3/2}}
```

Substitute $`z' = s\tan\theta`$. Then $`dz' = s\sec^2\theta\,d\theta`$, and $`z'^2 + s^2 = s^2(1 + \tan^2\theta) = s^2\sec^2\theta`$. The limits become $`\pm\pi/2`$:

```math
\vec{B}(\vec{r}) = -\frac{\mu_0 I}{4\pi}\hat{x}\int_{-\pi/2}^{\pi/2}d\theta\,\frac{\sec^2\theta\;s^2}{\sec^3\theta\;s^3} = -\frac{\mu_0 I}{4\pi s}\hat{x}\int_{-\pi/2}^{\pi/2}d\theta\,\cos\theta = -\frac{\mu_0 I}{4\pi s}\hat{x}\Big[\sin\theta\Big]_{-\pi/2}^{\pi/2} = -\frac{\mu_0 I}{2\pi s}\hat{x}
```

At a point on the $`+y`$ axis, $`\hat{\phi} = -\hat{x}`$. By symmetry, the result at any point is:

```math
\vec{B}(s\hat{s}) = +\frac{\mu_0 I}{2\pi s}\hat{\phi}
```

The field circles the wire, as a compass shows.

### Example: force between two parallel currents

**Problem.** Two long, straight, parallel currents $`I_1`$ and $`I_2`$ are a distance $`d`$ apart. Find the force between them.

Put $`I_1`$ on the $`z`$-axis and $`I_2`$ at $`x = d`$. At $`I_2`$, $`\hat{\phi} = \hat{y}`$, so the field of $`I_1`$ there is:

```math
\vec{B}_1(\text{at } I_2) = \frac{\mu_0 I_1}{2\pi d}\,\hat{y}
```

The force on $`I_2`$ per unit length is:

```math
\frac{\vec{F}}{l} = I_2\hat{z}\times\frac{\mu_0 I_1}{2\pi d}\hat{y} = -\frac{\mu_0 I_1 I_2}{2\pi d}\,\hat{x}
```

The force is attractive if $`I_1I_2 > 0`$ (same direction) and repulsive if $`I_1I_2 < 0`$ (opposite directions). This matches what is observed (Section 1).

### Example: on the axis of a circular loop

**Problem.** Find $`\vec{B}`$ a distance $`z`$ above the center of a circular loop of radius $`R`$ carrying a steady current $`I`$.

The field point is $`\vec{r} = z\hat{z}`$. A point on the loop is $`\vec{r}\,' = R\hat{s}(\phi')`$, where $`\hat{s}(\phi')`$ is the radial unit vector at angle $`\phi'`$:

```math
d\vec{l}\,' = R\,d\phi'\,\hat{\phi}\,', \qquad \vec{r}-\vec{r}\,' = z\hat{z} - R\hat{s}(\phi'), \qquad |\vec{r}-\vec{r}\,'| = \sqrt{z^2+R^2}
```

So:

```math
\vec{B} = \frac{\mu_0 I}{4\pi}\int_0^{2\pi}R\,d\phi'\,\frac{\hat{\phi}\,'\times\left(z\hat{z} - R\hat{s}(\phi')\right)}{\left(z^2+R^2\right)^{3/2}}
```

For the cross products, $`\hat{\phi}\,'\times\hat{z} = \hat{s}(\phi')`$ and $`\hat{\phi}\,'\times\hat{s}(\phi') = -\hat{z}`$. The unit vector $`\hat{s}(\phi')`$ changes direction around the loop, so we need fixed basis vectors before integrating:

```math
\hat{s}(\phi') = \cos\phi'\,\hat{x} + \sin\phi'\,\hat{y}
```

The $`\hat{x}`$ and $`\hat{y}`$ parts integrate to zero, because the integrals of $`\cos\phi'`$ and $`\sin\phi'`$ from $`0`$ to $`2\pi`$ are both zero. Only the $`\hat{z}`$ part is left:

```math
\vec{B} = \frac{\mu_0 I}{4\pi}\int_0^{2\pi}d\phi'\,\frac{R^2}{\left(z^2+R^2\right)^{3/2}}\,\hat{z} = \frac{\mu_0 I}{2}\,\frac{R^2}{\left(z^2+R^2\right)^{3/2}}\,\hat{z}
```

### Surface and volume currents

For surface and volume currents, Biot-Savart becomes:

```math
\vec{B}(\vec{r}) = \frac{\mu_0}{4\pi}\int\frac{\vec{K}(\vec{r}\,')\times\widehat{(\vec{r}-\vec{r}\,')}}{|\vec{r}-\vec{r}\,'|^2}\,da'
```

```math
\vec{B}(\vec{r}) = \frac{\mu_0}{4\pi}\int\frac{\vec{J}(\vec{r}\,')\times\widehat{(\vec{r}-\vec{r}\,')}}{|\vec{r}-\vec{r}\,'|^2}\,d^3r'
```

The principle of superposition applies to $`\vec{B}`$ fields.

## 10. Divergence and curl of B

### Ampère's law from the straight wire

Start with the field of a long straight current $`I`$ along the $`z`$-axis:

```math
\vec{B} = \frac{\mu_0 I}{2\pi s}\,\hat{\phi}
```

Take the line integral of $`\vec{B}`$ around a circle of radius $`s`$, centered on the wire and perpendicular to it:

```math
\oint\vec{B}\cdot d\vec{l} = \int_0^{2\pi}s\,d\phi\;\hat{\phi}\cdot\vec{B}(s) = \frac{\mu_0 I}{2\pi}\int_0^{2\pi}d\phi = \mu_0 I
```

The circle runs in the right-hand sense around the current.

The radius cancels, and this holds for other loops too. For a general step $`d\vec{l} = ds\,\hat{s} + s\,d\phi\,\hat{\phi} + dz\,\hat{z}`$:

```math
\vec{B}\cdot d\vec{l} = \frac{\mu_0 I}{2\pi}\,d\phi
```

Only the change in $`\phi`$ matters. So:

- $`\oint\vec{B}\cdot d\vec{l} = \mu_0 I`$ for any closed loop that goes around the wire once in the right-hand sense ($`\phi`$ changes by $`2\pi`$).
- $`\oint\vec{B}\cdot d\vec{l} = 0`$ for a closed loop that does not go around the wire ($`\phi`$ returns to its starting value).

By superposition, for many currents:

```math
\oint_C\vec{B}\cdot d\vec{l} = \mu_0 I_{\text{enc}}
```

Here $`I_{\text{enc}}`$ is the total current passing through the loop in the right-hand sense. This is the integral form of **Ampère's law**.

We can write $`I_{\text{enc}} = \int\vec{J}\cdot d\vec{a}`$ over any surface bounded by the loop. Then apply Stokes' theorem:

```math
\oint_C\vec{B}\cdot d\vec{l} = \int_S(\nabla\times\vec{B})\cdot d\vec{a} = \mu_0\int_S\vec{J}\cdot d\vec{a}
```

This applies to any surface, so the integrands are equal:

```math
\nabla\times\vec{B} = \mu_0\vec{J}
```

So far this rests only on the straight-wire result. Next we derive it for any steady current distribution, starting from Biot-Savart.

### General setup

To shorten the equations, define:

```math
\vec{u} \equiv \frac{\widehat{(\vec{r}-\vec{r}\,')}}{|\vec{r}-\vec{r}\,'|^2} = \frac{\vec{r}-\vec{r}\,'}{|\vec{r}-\vec{r}\,'|^3}
```

Biot-Savart is then:

```math
\vec{B}(\vec{r}) = \frac{\mu_0}{4\pi}\int\vec{J}(\vec{r}\,')\times\vec{u}\,d^3r'
```

The operator $`\nabla`$ acts on $`\vec{r}`$, not on $`\vec{r}\,'`$.

### Divergence of B

**Step 1: a vector identity.** Use $`(\vec{A}\times\vec{B})_k = \varepsilon_{kij}A_iB_j`$. Then, by the product rule:

```math
\nabla\cdot(\vec{A}\times\vec{B}) = \varepsilon_{kij}\nabla_k(A_iB_j) = B_j\,\varepsilon_{jki}\nabla_kA_i - A_i\,\varepsilon_{ikj}\nabla_kB_j = \vec{B}\cdot(\nabla\times\vec{A}) - \vec{A}\cdot(\nabla\times\vec{B})
```

**Step 2: apply it.**

```math
\nabla\cdot\left(\vec{J}(\vec{r}\,')\times\vec{u}\right) = \left(\nabla\times\vec{J}(\vec{r}\,')\right)\cdot\vec{u} - \vec{J}(\vec{r}\,')\cdot(\nabla\times\vec{u})
```

The first term is zero, since $`\vec{J}(\vec{r}\,')`$ is not a function of $`\vec{r}`$.

**Step 3: show $`\nabla\times\vec{u} = 0`$.** First show that $`\nabla\times(\hat{r}/r^2) = 0`$. Write $`\hat{r}/r^2 = \vec{r}/r^3`$, with $`r^2 = r_pr_p`$:

```math
\left(\nabla\times\frac{\hat{r}}{r^2}\right)_k = \varepsilon_{klm}\nabla_l\left(r_m(r_pr_p)^{-3/2}\right) = \varepsilon_{klm}\left(\delta_{lm}r^{-3} + r_m\left(-\tfrac{3}{2}\right)r^{-5}\,2\delta_{pl}r_p\right)
```

This is zero because:

- $`\varepsilon_{klm}\delta_{lm} = 0`$ ($`\varepsilon`$ is antisymmetric in $`l`$ and $`m`$, and $`\delta`$ is symmetric).
- $`\varepsilon_{klm}r_mr_l = 0`$ (this is $`\vec{r}\times\vec{r}`$).

That calculation only holds away from $`r = 0`$. To check that the origin doesn't add a delta function, use the divergence theorem in its curl form on a small sphere around the origin:

```math
\int_{\mathcal{V}}\nabla\times\frac{\hat{r}}{r^2}\,d^3r = \oint_S d\vec{a}\times\frac{\hat{r}}{r^2} = 0
```

This vanishes because $`d\vec{a}`$ points along $`\hat{r}`$ on the sphere, and $`\hat{r}\times\hat{r} = 0`$.

Now define $`\vec{R} = \vec{r} - \vec{r}\,'`$. Treating $`\vec{r}\,'`$ as a constant, $`\nabla`$ with respect to $`\vec{r}`$ is the same as $`\nabla`$ with respect to $`\vec{R}`$. So $`\nabla\times\vec{u} = 0`$ too.

**Result.** Both terms vanish, so, from Biot-Savart:

```math
\nabla\cdot\vec{B} = 0
```

### Curl of B

**Step 1: another identity.** Find $`\nabla\times(\vec{A}\times\vec{B})`$ with index notation:

```math
\left(\nabla\times(\vec{A}\times\vec{B})\right)_k = \varepsilon_{klm}\nabla_l(\vec{A}\times\vec{B})_m = \varepsilon_{klm}\nabla_l\left(\varepsilon_{mpq}A_pB_q\right)
```

Use the contraction rule:

```math
\varepsilon_{ijk}\varepsilon_{lmk} = \delta_{il}\delta_{jm} - \delta_{im}\delta_{jl}
```

Then:

```math
\left(\delta_{kp}\delta_{lq} - \delta_{kq}\delta_{pl}\right)\nabla_l(A_pB_q) = \left(\delta_{kp}\delta_{lq} - \delta_{kq}\delta_{pl}\right)\left((\nabla_lA_p)B_q + A_p(\nabla_lB_q)\right)
```

```math
= (\nabla_lA_k)B_l - (\nabla_lA_l)B_k + A_k(\nabla_lB_l) - A_l(\nabla_lB_k)
```

In vector form:

```math
\nabla\times(\vec{A}\times\vec{B}) = (\vec{B}\cdot\nabla)\vec{A} - (\vec{A}\cdot\nabla)\vec{B} + (\nabla\cdot\vec{B})\vec{A} - (\nabla\cdot\vec{A})\vec{B}
```

**Step 2: apply it.** With $`\vec{A} = \vec{J}(\vec{r}\,')`$ and $`\vec{B} = \vec{u}`$:

```math
\nabla\times\left(\vec{J}(\vec{r}\,')\times\vec{u}\right) = (\vec{u}\cdot\nabla)\vec{J}(\vec{r}\,') - (\vec{J}(\vec{r}\,')\cdot\nabla)\vec{u} + (\nabla\cdot\vec{u})\vec{J}(\vec{r}\,') - (\nabla\cdot\vec{J}(\vec{r}\,'))\vec{u}
```

The first and last terms are zero, since $`\vec{J}(\vec{r}\,')`$ doesn't depend on $`\vec{r}`$. Two facts handle the others:

- $`\nabla\cdot\vec{u} = 4\pi\delta^{(3)}(\vec{r}-\vec{r}\,')`$, the divergence of $`\hat{r}/r^2`$ shifted by $`\vec{r}\,'`$.
- $`\vec{u}`$ depends only on $`\vec{r}-\vec{r}\,'`$, so $`\nabla\vec{u} = -\nabla'\vec{u}`$.

```math
\nabla\times\left(\vec{J}(\vec{r}\,')\times\vec{u}\right) = \vec{J}(\vec{r}\,')\,4\pi\delta^{(3)}(\vec{r}-\vec{r}\,') + (\vec{J}(\vec{r}\,')\cdot\nabla')\vec{u}
```

**Step 3: integrate.** The delta function does the first integral:

```math
\nabla\times\vec{B} = \frac{\mu_0}{4\pi}\int d^3r'\left\{\vec{J}(\vec{r}\,')\,4\pi\delta^{(3)}(\vec{r}-\vec{r}\,') + (\vec{J}(\vec{r}\,')\cdot\nabla')\vec{u}\right\} = \mu_0\vec{J}(\vec{r}) + \frac{\mu_0}{4\pi}\int d^3r'\,(\vec{J}(\vec{r}\,')\cdot\nabla')\vec{u}
```

**Step 4: the leftover integral is zero.** Take its $`k`$th component and use the product rule, with $`u_k = (r_k - r_k')/|\vec{r}-\vec{r}\,'|^3`$:

```math
J_i\nabla_i'\left(\frac{r_k-r_k'}{|\vec{r}-\vec{r}\,'|^3}\right) = \nabla_i'\left(J_i\frac{r_k-r_k'}{|\vec{r}-\vec{r}\,'|^3}\right) - (\nabla_i'J_i)\frac{r_k-r_k'}{|\vec{r}-\vec{r}\,'|^3}
```

For steady currents $`\partial\rho/\partial t = 0`$, so continuity gives $`\nabla'\cdot\vec{J}(\vec{r}\,') = 0`$ and the last term drops. The divergence theorem turns what remains into a surface integral:

```math
\int_{\mathcal{V}}d^3r'\,\nabla_i'\left(J_i\frac{r_k-r_k'}{|\vec{r}-\vec{r}\,'|^3}\right) = \oint_S d\vec{a}\cdot\vec{J}\,\frac{r_k-r_k'}{|\vec{r}-\vec{r}\,'|^3} = 0
```

The Biot-Savart volume $`\mathcal{V}`$ covers all of $`\vec{J}`$. Extend it to all of space by using $`\vec{J} = 0`$ outside, so that $`\vec{J} = 0`$ on the surface $`S`$.

**Result.** For any steady current distribution:

```math
\nabla\times\vec{B} = \mu_0\vec{J}
```

## 11. Applying Ampère's law

In highly symmetric situations, Ampère's law can find $`\vec{B}`$, just as Gauss's law found $`\vec{E}`$. The recipe:

1. Use symmetry to find the direction of $`\vec{B}`$, and which coordinates each component of $`\vec{B}`$ is independent of.
2. Design an Amperian loop.
3. Apply Ampère's law to the loop and solve for $`\vec{B}`$.

### Common symmetries

| Symmetry of the currents | What it means for $`\vec{B}`$ | Compared to $`\vec{E}`$ |
| --- | --- | --- |
| Translation by any distance along $`z`$ | $`\vec{B}`$ is independent of $`z`$ | Same |
| Rotation by any angle $`\phi`$ about $`z`$ | The radial, azimuthal and longitudinal components are independent of $`\phi`$. On the $`z`$-axis, $`\vec{B}`$ is parallel to the $`z`$-axis. | Same |
| Reflection in a plane (normal $`\hat{n}`$) | On the plane, $`\vec{B}`$ is perpendicular to the plane. For a point $`P`$ and its mirror point $`P'`$: $`B^\perp_{P'} = B^\perp_P`$ and $`B^\parallel_{P'} = -B^\parallel_P`$. | Different, since $`\vec{B}`$ is an axial vector |

In the last row, $`\perp`$ and $`\parallel`$ mean perpendicular and parallel to the mirror plane.

### Example: straight current

**Problem.** Find $`\vec{B}`$ from a straight current $`I`$ along the $`z`$-axis.

**Symmetry.**

- Translations in $`z`$: $`\vec{B}`$ is independent of $`z`$.
- Rotations about the $`z`$-axis: $`B_s`$, $`B_\phi`$ and $`B_z`$ are independent of $`\phi`$.
- Reflections in any plane containing the $`z`$-axis: $`\vec{B}`$ on that plane is perpendicular to it, so $`B_s = B_z = 0`$ and the field is azimuthal.

So $`\vec{B} = B(s)\,\hat{\phi}`$.

**Amperian loop.** Use a circle of radius $`s`$ in the $`xy`$-plane, centered on the origin, running counterclockwise when looking down from $`+z`$:

```math
\oint_C\vec{B}\cdot d\vec{l} = 2\pi s\,B(s)
```

The current enclosed, going up through the loop, is $`I_{\text{enc}} = I`$.

**Apply Ampère's law.**

```math
2\pi s\,B(s) = \mu_0 I \quad\Longrightarrow\quad B(s) = \frac{\mu_0 I}{2\pi s}
```

This matches the Biot-Savart result (Section 9).

(Margin note: comment on a thick wire. Only $`I_{\text{enc}}`$ matters, so outside the wire this result is the same whether the current fills the wire's volume or flows on its surface, as long as it is cylindrically symmetric.)

### Example: infinite current sheet

**Problem.** Find $`\vec{B}`$ from an infinite uniform current sheet $`\vec{K} = K\hat{x}`$ flowing in the $`xy`$-plane.

**Symmetry.**

- Translations in $`x`$ and $`y`$: $`\vec{B}`$ is independent of $`x`$ and $`y`$.
- Reflections in any $`y = \text{constant}`$ plane: these leave the sheet unchanged, and $`\vec{B}`$ on the plane is perpendicular to it, so $`\vec{B}`$ is along $`\hat{y}`$.
- Reflection in the $`xy`$-plane: $`\vec{B}`$ is parallel to this plane, so it flips: $`B(-z) = -B(z)`$.

So $`\vec{B} = B(z)\,\hat{y}`$.

**Amperian loop.** Use a rectangle in the $`yz`$-plane centered on the origin, with width $`2a`$ and corners at heights $`\pm z`$. Draw $`y`$ to the right and $`z`$ up, and go around counterclockwise, so the loop's normal is $`+\hat{x}`$, out of the page. The top side runs along $`-\hat{y}`$, the bottom side along $`+\hat{y}`$, and the vertical sides give nothing:

```math
\oint_C\vec{B}\cdot d\vec{l} = 2a\,B(-z) + (-2a)\,B(z) = -4a\,B(z)
```

The current through the rectangle, out of the page, is $`2aK`$.

**Apply Ampère's law.** $`-4aB(z) = \mu_0(2aK)`$, so $`B(z) = -\tfrac{1}{2}\mu_0K`$ for $`z > 0`$:

```math
\vec{B} = \begin{cases} -\frac{1}{2}\mu_0 K\,\hat{y} & z > 0 \\[1ex] +\frac{1}{2}\mu_0 K\,\hat{y} & z < 0 \end{cases}
```

### Example: long solenoid

**Problem.** A long solenoid is a cylinder of radius $`R`$ with $`n`$ windings per unit length, carrying current $`I`$. Find $`\vec{B}`$, assuming $`n`$ is large (closely wound).

For large $`n`$, treat the current as a uniform surface current $`K = nI`$ going around the cylinder. The longitudinal part of the current makes a field that is negligible compared to the circular part.

**Symmetry.**

- Translations in $`z`$: $`\vec{B}`$ is independent of $`z`$.
- Rotations about the $`z`$-axis: $`B_\phi`$, $`B_z`$ and $`B_s`$ are independent of $`\phi`$.
- Reflections in any plane perpendicular to the $`z`$-axis: $`\vec{B}`$ on the plane is perpendicular to it, so $`B_\phi = B_s = 0`$.

So $`\vec{B} = B(s)\,\hat{z}`$.

**Amperian loops.** Use rectangles in the $`yz`$-plane with height $`h`$. $`\vec{B}`$ is along $`z`$, so only the two vertical sides count.

Rectangle outside the solenoid, with vertical sides at $`d_1`$ and $`d_2`$. It encloses no current:

```math
\oint_C\vec{B}\cdot d\vec{l} = h\left(B(d_1) - B(d_2)\right) = 0 \quad\Longrightarrow\quad B(d_1) = B(d_2)
```

So $`B`$ is constant outside the solenoid. Far away, $`B`$ must fall off at least as $`1/r`$, so $`B \to 0`$. A constant that goes to $`0`$ is $`0`$, so $`B(s) = 0`$ for $`s > R`$.

Rectangle straddling the surface, with one side at $`s_1`$ inside and the other at $`s_2`$ outside. It encloses $`I_{\text{enc}} = (nI)h`$, going into the page. Since $`B(s_2) = 0`$:

```math
h\,B(s_1) = \mu_0 nIh
```

```math
B(s) = \begin{cases} \mu_0 nI & s < R \quad (\text{uniform inside}) \\ 0 & s > R \end{cases}
```

### Example: toroidal solenoid (donut)

**Problem.** A torus is tightly wound with $`N`$ total turns, carrying current $`I`$. Find $`\vec{B}`$.

Neglect the azimuthal part of the current. Treat the winding as a surface current $`K = nI`$ ($`n`$ = turns per unit length) that flows radially and vertically around the torus.

**Symmetry.**

- Rotations about the $`z`$-axis: $`B_s`$, $`B_\phi`$ and $`B_z`$ are independent of $`\phi`$.
- Reflections in any plane containing the $`z`$-axis: these leave the current unchanged, so $`B_s = B_z = 0`$ and the field is azimuthal.

So $`\vec{B} = B(s,z)\,\hat{\phi}`$.

**Amperian loop.** Use a circle of radius $`s`$ around the $`z`$-axis:

```math
\oint_C\vec{B}\cdot d\vec{l} = 2\pi s\,B(s,z)
```

- Circle outside the torus: $`I_{\text{enc}} = 0`$, so $`\vec{B} = 0`$.
- Circle inside the torus: $`I_{\text{enc}} = NI`$.

```math
B(s,z) = \begin{cases} \dfrac{\mu_0 NI}{2\pi s} & \text{inside torus} \\[2ex] 0 & \text{outside torus} \end{cases}
```

## 12. The magnetic vector potential

In electrostatics, $`\nabla\times\vec{E} = 0`$ led to $`\vec{E} = -\nabla V`$, because the curl of a gradient is zero. Now the divergence of a curl is zero, so writing

```math
\vec{B} = \nabla\times\vec{A}
```

guarantees $`\nabla\cdot\vec{B} = 0`$. $`\vec{A}`$ is called the **vector potential**.

Ampère's law becomes:

```math
\nabla\times\vec{B} = \nabla\times(\nabla\times\vec{A}) = \nabla(\nabla\cdot\vec{A}) - \nabla^2\vec{A} = \mu_0\vec{J}
```

**Choosing $`\vec{A}`$.** We can add any function with zero curl to $`\vec{A}`$ without changing $`\vec{B}`$. That means we can add the gradient of any scalar function. Suppose we have a vector potential $`\vec{A}^{(0)}`$, and add a gradient:

```math
\vec{A} = \vec{A}^{(0)} + \nabla\chi \quad\Longrightarrow\quad \nabla\cdot\vec{A} = \nabla\cdot\vec{A}^{(0)} + \nabla^2\chi
```

We can always find a $`\chi`$ with:

```math
\nabla^2\chi = -\nabla\cdot\vec{A}^{(0)}
```

This is a Poisson-type equation. So we can always choose an $`\vec{A}`$ with $`\nabla\cdot\vec{A} = 0`$. Ampère's law then becomes three Poisson equations, one for each component:

```math
\nabla^2\vec{A} = -\mu_0\vec{J}
```

Compare $`\nabla^2V = -\rho/\varepsilon_0`$, whose solution we already know. If $`\vec{J} \to 0`$ at spatial infinity, then:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int d^3r'\,\frac{\vec{J}(\vec{r}\,')}{|\vec{r}-\vec{r}\,'|}
```

**How useful is $`\vec{A}`$?** In magnetostatics, $`\vec{A}`$ is not as useful as $`V`$:

- It is still a vector.
- It has no simple interpretation in terms of work or potential energy.

It becomes more useful with time dependence and in quantum theory. There it joins $`V`$ in the four-potential:

```math
A^\mu: \quad A^0 = V, \quad A^k = (\vec{A})_k \qquad (\mu = 0, 1, 2, 3)
```

The coupling to the electron and positron in QED is:

```math
e\,\bar{\psi}\gamma^\mu A_\mu\psi
```

## 13. Example: rotating shell of charge

**Problem.** A spherical shell of radius $`R`$ has uniform surface charge $`\sigma`$ and spins with constant angular velocity $`\vec{\omega}`$. Find the vector potential everywhere.

### Setup

The integration is easier if we put the field point on the $`z`$-axis and tilt $`\vec{\omega}`$ by an angle $`\psi`$ in the $`xz`$-plane:

```math
\vec{r} = r\hat{z}, \qquad \vec{\omega} = \omega\cos\psi\,\hat{z} + \omega\sin\psi\,\hat{x}
```

A point on the shell, its distance from $`\vec{r}`$, and the area element are:

```math
\vec{r}\,' = R\sin\theta'\cos\phi'\,\hat{x} + R\sin\theta'\sin\phi'\,\hat{y} + R\cos\theta'\,\hat{z}
```

```math
|\vec{r}-\vec{r}\,'| = \left((r-R\cos\theta')^2 + R^2\sin^2\theta'\right)^{1/2} = \left(r^2 - 2Rr\cos\theta' + R^2\right)^{1/2}
```

```math
da' = R^2\sin\theta'\,d\theta'\,d\phi'
```

The surface current is $`\vec{K} = \sigma\vec{v}`$, with velocity $`\vec{v} = \vec{\omega}\times\vec{r}\,'`$:

```math
\vec{v} = R\omega\left\{-\cos\psi\sin\theta'\sin\phi'\,\hat{x} + \left(\cos\psi\sin\theta'\cos\phi' - \sin\psi\cos\theta'\right)\hat{y} + \sin\psi\sin\theta'\sin\phi'\,\hat{z}\right\}
```

### The integral

The surface version of the formula for $`\vec{A}`$ is:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int da'\,\frac{\vec{K}(\vec{r}\,')}{|\vec{r}-\vec{r}\,'|}
```

The integrals of $`\sin\phi'`$ and $`\cos\phi'`$ from $`0`$ to $`2\pi`$ are both zero. This kills all the terms in $`\vec{v}`$ but one, the $`-\sin\psi\cos\theta'\,\hat{y}`$ term. The $`\phi'`$ integral of that term gives $`2\pi`$, and $`(\mu_0/4\pi)(2\pi)(R^2)(R\omega\sigma) = \tfrac{1}{2}\mu_0R^3\omega\sigma`$:

```math
\vec{A}(\vec{r}) = \frac{1}{2}\mu_0R^3\omega\sigma\int_0^{\pi}d\theta'\,\sin\theta'\,\frac{(-\sin\psi\cos\theta')\,\hat{y}}{\left(r^2+R^2-2Rr\cos\theta'\right)^{1/2}}
```

Let $`u = r^2 + R^2 - 2Rr\cos\theta'`$. Then:

```math
du = 2Rr\sin\theta'\,d\theta', \qquad \cos\theta' = \frac{r^2+R^2-u}{2Rr}
```

The limits are $`u = (r-R)^2`$ at $`\theta' = 0`$, and $`u = (r+R)^2`$ at $`\theta' = \pi`$:

```math
\vec{A}(\vec{r}) = -\frac{1}{2}\mu_0R^3\omega\sin\psi\,\hat{y}\,\sigma\;\frac{1}{4R^2r^2}\int_{(r-R)^2}^{(r+R)^2}du\left(u^{-1/2}(r^2+R^2) - u^{1/2}\right)
```

Integrate:

```math
\left[2u^{1/2}(r^2+R^2) - \frac{2}{3}u^{3/2}\right]_{(r-R)^2}^{(r+R)^2}
```

The square root is always positive, so $`\sqrt{u} = |r+R|`$ at the top and $`|r-R|`$ at the bottom. Factoring those out and collecting terms:

```math
= \frac{4}{3}|r+R|\left(r^2+R^2-rR\right) - \frac{4}{3}|r-R|\left(r^2+R^2+rR\right)
```

Now there are two cases:

```math
r > R: \quad \frac{4}{3}r(-2rR) + \frac{4}{3}R\cdot 2\left(r^2+R^2\right) = \frac{8}{3}R^3
```

```math
r < R: \quad \frac{4}{3}R(-2rR) + \frac{4}{3}r\cdot 2\left(r^2+R^2\right) = \frac{8}{3}r^3
```

Putting these into the prefactor:

```math
\vec{A}(\vec{r}) = -\frac{\sigma\mu_0\omega}{3}\sin\psi\,\hat{y}\begin{cases} \dfrac{R^4}{r^2} & r > R \\[2ex] Rr & r < R \end{cases}
```

### Result

Now $`\vec{\omega}\times\vec{r} = -r\omega\sin\psi\,\hat{y}`$, which removes our special choice of axes:

```math
\vec{A}(\vec{r}) = \begin{cases} \dfrac{1}{3}\mu_0R\sigma\,\vec{\omega}\times\vec{r} & r < R \quad (\text{inside sphere}) \\[2ex] \dfrac{\mu_0\sigma R^4}{3r^3}\,\vec{\omega}\times\vec{r} & r > R \quad (\text{outside sphere}) \end{cases}
```

If $`\vec{\omega} = \omega\hat{z}`$, then in spherical coordinates:

```math
\vec{A}(r,\theta,\phi) = \begin{cases} \dfrac{\mu_0R\omega\sigma}{3}\,r\sin\theta\,\hat{\phi} & \text{inside} \\[2ex] \dfrac{\mu_0R^4\omega\sigma}{3}\,\dfrac{\sin\theta}{r^2}\,\hat{\phi} & \text{outside} \end{cases}
```

### Magnetic field inside the shell

Only $`A_\phi`$ is nonzero, so the curl in spherical coordinates has two terms:

```math
\vec{B} = \nabla\times\vec{A} = \frac{1}{r\sin\theta}\frac{\partial}{\partial\theta}\left(\sin\theta\,A_\phi\right)\hat{r} - \frac{1}{r}\frac{\partial}{\partial r}\left(rA_\phi\right)\hat{\theta}
```

```math
= \frac{\mu_0R\omega\sigma}{3}\left\{2\cos\theta\,\hat{r} - 2\sin\theta\,\hat{\theta}\right\}
```

Since $`\hat{z} = \cos\theta\,\hat{r} - \sin\theta\,\hat{\theta}`$:

```math
\vec{B} = \frac{2}{3}\mu_0\sigma R\omega\,\hat{z} = \frac{2}{3}\mu_0\sigma R\,\vec{\omega}
```

The field inside the shell is **uniform**.

## 14. Example: A for an infinite solenoid

**Problem.** Find $`\vec{A}`$ for an infinite solenoid with $`n`$ turns per unit length, radius $`R`$ and current $`I`$.

We can't use the integral of $`\vec{J}(\vec{r}\,')/|\vec{r}-\vec{r}\,'|`$ here, because $`\vec{J}`$ is not finite-ranged: the integral needs $`\vec{J} \to 0`$ at infinity.

**A different trick.** By Stokes' theorem, the line integral of $`\vec{A}`$ around a loop equals the flux of $`\vec{B}`$ through the loop:

```math
\oint_C\vec{A}\cdot d\vec{l} = \int_S(\nabla\times\vec{A})\cdot d\vec{a} = \int_S\vec{B}\cdot d\vec{a}
```

**Symmetry.** $`\vec{A}`$ is an ordinary vector, like $`\vec{J}`$.

- Reflections in any plane parallel to the $`xy`$-plane: these leave the current unchanged, so $`\vec{A}`$ must lie in such planes. It can only be radial or azimuthal.
- Translations in $`z`$: $`\vec{A}`$ is independent of $`z`$.
- Rotations: $`A_s`$ and $`A_\phi`$ are independent of $`\phi`$.
- Reflect in any plane containing the $`z`$-axis, then reverse the current (which sends $`\vec{A} \to -\vec{A}`$). This returns the original solenoid, and the two steps together flip the radial part, so there is no radial component.

So $`\vec{A}(\vec{r}) = A(s)\,\hat{\phi}`$.

**Loop.** With the solenoid coaxial with the $`z`$-axis, choose a circle in the $`xy`$-plane centered on the origin. Inside the solenoid, $`B = \mu_0nI`$ (Section 11).

For $`s < R`$:

```math
\oint_C\vec{A}\cdot d\vec{l} = 2\pi s\,A(s) = B\pi s^2 = \mu_0 In\pi s^2 \quad\Longrightarrow\quad A(s) = \frac{\mu_0 nI}{2}\,s
```

For $`s > R`$, the flux stops at the solenoid's radius:

```math
2\pi s\,A(s) = \mu_0 In\pi R^2 \quad\Longrightarrow\quad A(s) = \frac{\mu_0 In}{2}\,\frac{R^2}{s}
```

Typically, $`\vec{A}`$ points in the direction of the current, as it does here.

## 15. Summary: how J, A and B are related

![Diagram: J, A and B form a triangle; each arrow shows how to get one from another](images/ch5-j-a-b-triangle.svg)

In $`\oint\vec{A}\cdot d\vec{l} = \int\vec{B}\cdot d\vec{a}`$, the line integral runs around a loop $`C`$, and the flux goes through a surface $`S`$ bounded by $`C`$.

## 16. Boundary conditions at a surface current

Take a surface carrying surface current $`\vec{K}`$, with unit normal $`\hat{n}`$ pointing from below to above.

### Perpendicular component of B

Use $`\oint\vec{B}\cdot d\vec{a} = 0`$ on a pillbox straddling the surface, with height $`2\varepsilon`$ and area $`A`$. For small $`\varepsilon`$ and $`A`$:

```math
\oint\vec{B}\cdot d\vec{a} = A\,B^\perp_{\text{above}} - A\,B^\perp_{\text{below}}
```

Take $`\varepsilon \to 0`$ with $`A`$ small but nonzero. The side walls shrink, so the tangential components contribute nothing, above or below. So:

```math
B^\perp_{\text{above}} = B^\perp_{\text{below}}
```

The perpendicular component of $`\vec{B}`$ is continuous through a surface current.

### Tangential component of B

Take a rectangular loop straddling the surface, with its plane perpendicular to $`\vec{K}`$. It has tangential length $`l`$ (small but nonzero) and height $`\varepsilon`$ on each side. As $`\varepsilon \to 0`$, the normal components contribute nothing to $`\oint\vec{B}\cdot d\vec{l}`$. The enclosed current is $`Kl`$:

```math
l\left(B^\parallel_{\text{above}} - B^\parallel_{\text{below}}\right) = \mu_0 I_{\text{enc}} = \mu_0 K l
```

Now let the side $`\vec{l}`$ make an angle $`\theta`$ with the direction of $`\vec{K}\times\hat{n}`$ (margin note). The current through the loop is then $`Kl\cos\theta`$, which equals $`(\vec{K}\times\hat{n})\cdot\vec{l}`$. So for any tangential $`\vec{l}`$:

```math
\left(\vec{B}_{\text{above}} - \vec{B}_{\text{below}}\right)\cdot\vec{l} = \mu_0\left(\vec{K}\times\hat{n}\right)\cdot\vec{l}
```

### Combined

```math
\vec{B}_{\text{above}} - \vec{B}_{\text{below}} = \mu_0\,\vec{K}\times\hat{n}
```

- The component parallel to $`\vec{K}`$ is continuous through the surface.
- Only the component perpendicular to both $`\vec{K}`$ and $`\hat{n}`$ is discontinuous.

**Check.** For the current sheet in Section 11, $`\vec{K} = K\hat{x}`$ and $`\hat{n} = \hat{z}`$, so $`\mu_0\vec{K}\times\hat{n} = -\mu_0K\hat{y}`$. This matches the jump from $`+\tfrac{1}{2}\mu_0K\hat{y}`$ below to $`-\tfrac{1}{2}\mu_0K\hat{y}`$ above.

### Vector potential

The vector potential is continuous across a surface current:

```math
\vec{A}_{\text{above}} = \vec{A}_{\text{below}}
```

- $`\nabla\cdot\vec{A} = 0`$ makes the normal component continuous (same pillbox argument).
- $`\nabla\times\vec{A} = \vec{B}`$ gives $`\oint\vec{A}\cdot d\vec{l} = \int\vec{B}\cdot d\vec{a}`$. For a loop straddling the surface, the flux goes to zero as $`\varepsilon \to 0`$, so the tangential component is continuous.

A discontinuity in $`\vec{A}`$ would lead to a singularity in $`\vec{B}`$. The derivative of $`\vec{A}`$ is discontinuous, since it is related to $`\vec{B}`$.

## 17. Multipole expansion and the magnetic dipole

If we only want $`\vec{A}`$ (and $`\vec{B}`$) far from a current distribution, we can use the Legendre expansion, with $`r'/r`$ small:

```math
\frac{1}{|\vec{r}-\vec{r}\,'|} = \frac{1}{r}\sum_{n=0}^{\infty}\left(\frac{r'}{r}\right)^n P_n(\cos\theta), \qquad \text{where}\quad \vec{r}\cdot\vec{r}\,' = rr'\cos\theta
```

Then:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi}\int d^3r'\,\frac{\vec{J}(\vec{r}\,')}{|\vec{r}-\vec{r}\,'|} = \frac{\mu_0}{4\pi r}\sum_{n=0}^{\infty}\int d^3r'\left(\frac{r'}{r}\right)^n P_n(\cos\theta)\,\vec{J}(\vec{r}\,')
```

Assume $`\vec{J}`$ is localized and divergenceless (steady). With $`P_0 = 1`$ and $`P_1 = \cos\theta`$, the first two terms are:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi r}\left\{\int d^3r'\,\vec{J}(\vec{r}\,') + \int d^3r'\,\vec{J}(\vec{r}\,')\,\frac{r'}{r}\cos\theta + \dots\right\}
```

### The monopole term is always zero

Consider the $`i`$th component. By the product rule:

```math
\nabla'\cdot\left(r_i'\vec{J}(\vec{r}\,')\right) = (\nabla'r_i')\cdot\vec{J}(\vec{r}\,') + r_i'\left(\nabla'\cdot\vec{J}(\vec{r}\,')\right) = J_i(\vec{r}\,')
```

The last step uses $`\nabla'\cdot\vec{J}(\vec{r}\,') = 0`$, and $`\nabla'r_i'`$ is the unit vector along $`i`$. Integrate over a volume that contains all of $`\vec{J}`$:

```math
\int d^3r'\,J_i(\vec{r}\,') = \int d^3r'\,\nabla'\cdot\left(r_i'\vec{J}(\vec{r}\,')\right) = \oint r_i'\vec{J}(\vec{r}\,')\cdot d\vec{a}\,' = 0
```

The surface integral is zero because $`\vec{J}`$ is localized. So the monopole term always vanishes:

```math
\int d^3r'\,\vec{J}(\vec{r}\,') = 0
```

### The dipole term

The dipole term is the leading one. Since $`r'\cos\theta = \vec{r}\cdot\vec{r}\,'/r`$:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi r^3}\int d^3r'\,\vec{J}(\vec{r}\,')\,\vec{r}\cdot\vec{r}\,' + \dots
```

**Step 1: a symmetry relation.** Again because $`\vec{J}`$ is localized:

```math
\int d^3r'\,\nabla'\cdot\left(r_i'r_j'\vec{J}(\vec{r}\,')\right) = \oint r_i'r_j'\vec{J}(\vec{r}\,')\cdot d\vec{a}\,' = 0
```

Expanding with the product rule, and dropping the $`\nabla'\cdot\vec{J}`$ term:

```math
0 = \int d^3r'\left[(\nabla'r_i')\cdot\vec{J}\,r_j' + (\nabla'r_j')\cdot\vec{J}\,r_i' + r_i'r_j'\left(\nabla'\cdot\vec{J}\right)\right] = \int d^3r'\left(J_ir_j' + J_jr_i'\right) \qquad (\star)
```

**Step 2: the $`i`$th component of the integral.** Use $`(\star)`$ to replace the integral with half the antisymmetric combination. Then write that combination with two $`\varepsilon`$'s, using the contraction rule from Section 10:

```math
\int d^3r'\,J_i(\vec{r}\,')\,r_jr_j' = r_j\int d^3r'\,J_i(\vec{r}\,')\,r_j' = \frac{1}{2}r_j\int d^3r'\left(J_ir_j' - J_jr_i'\right)
```

```math
= \frac{1}{2}r_j\int d^3r'\,r_k'J_l(\vec{r}\,')\left(\delta_{li}\delta_{kj} - \delta_{lj}\delta_{ik}\right) = \frac{1}{2}r_j\int d^3r'\,r_k'J_l(\vec{r}\,')\,\varepsilon_{lkq}\varepsilon_{ijq}
```

```math
= -\frac{1}{2}\varepsilon_{ijq}r_j\int d^3r'\,\varepsilon_{klq}r_k'J_l = -\frac{1}{2}\varepsilon_{ijq}r_j\int d^3r'\,\left(\vec{r}\,'\times\vec{J}\right)_q = -\frac{1}{2}\left[\vec{r}\times\int d^3r'\left(\vec{r}\,'\times\vec{J}\right)\right]_i
```

A useful form of the same result (margin note):

```math
\int d^3r'\,r_i'J_j = \frac{1}{2}\varepsilon_{ijm}\int d^3r'\left(\vec{r}\,'\times\vec{J}\right)_m
```

**Step 3: define the dipole moment.** The **magnetic dipole moment** is:

```math
\vec{m} = \frac{1}{2}\int d^3r'\,\vec{r}\,'\times\vec{J}(\vec{r}\,')
```

Then the vector potential is:

```math
\vec{A}(\vec{r}) = \frac{\mu_0}{4\pi r^3}\left(-\vec{r}\times\vec{m}\right) + \dots = \frac{\mu_0}{4\pi}\,\frac{\vec{m}\times\vec{r}}{r^3} + \dots
```

**$`\vec{m}`$ is independent of the choice of reference point.** Moving the origin by a constant vector $`\vec{a}`$ changes $`\vec{m}`$ by $`\tfrac{1}{2}\vec{a}\times\int\vec{J}\,d^3r'`$. That is zero, because the monopole term vanishes.

### A current loop in a plane

For a current in a loop in a given plane, of any shape, $`\vec{J}\,d^3r'`$ becomes $`I\,d\vec{l}`$:

```math
\vec{m} = \frac{1}{2}\oint_{\text{loop}}\vec{r}\,'\times I\,d\vec{l}
```

Recall that $`|\vec{a}\times\vec{b}| = |\vec{a}||\vec{b}|\sin\theta`$ is the area of the parallelogram with sides $`\vec{a}`$ and $`\vec{b}`$, which is twice the area of the triangle. The vectors $`\vec{r}\,'`$ and $`d\vec{l}`$ form a thin triangle of area $`da`$, so $`\vec{r}\,'\times d\vec{l} = 2\,da\,\hat{n}`$. Therefore:

```math
\vec{m} = I\int d\vec{a} = I\vec{a}
```

The magnitude of $`\vec{a}`$ is the area of the loop. Its direction is normal to the loop, set by the right-hand rule.

**Loops in several planes.** Use superposition. Take a loop bent like a bookend, with every side of length $`w`$. Add and subtract a current along the fold, so it becomes two square loops in different planes:

```math
\vec{m}_1 = Iw^2\hat{z}, \qquad \vec{m}_2 = Iw^2\hat{y}, \qquad \vec{m} = \vec{m}_1 + \vec{m}_2 = Iw^2\left(\hat{y} + \hat{z}\right)
```

### Field of a dipole

For $`\vec{m} = m\hat{z}`$ at the origin:

```math
\vec{A}_{\text{dip}}(\vec{r}) = \frac{\mu_0 m}{4\pi}\,\frac{\hat{z}\times\hat{r}}{r^2} = \frac{\mu_0 m\sin\theta}{4\pi r^2}\,\hat{\phi}
```

The magnetic field is then:

```math
\vec{B}_{\text{dip}}(\vec{r}) = \nabla\times\vec{A} = \frac{1}{r\sin\theta}\frac{\partial}{\partial\theta}\left(\sin\theta\,A_\phi\right)\hat{r} - \frac{1}{r}\frac{\partial}{\partial r}\left(rA_\phi\right)\hat{\theta}
```

```math
= \frac{\mu_0 m}{4\pi}\left\{\frac{1}{r\sin\theta}\,\frac{2\sin\theta\cos\theta}{r^2}\,\hat{r} - \frac{\sin\theta}{r}\left(-\frac{1}{r^2}\right)\hat{\theta}\right\} = \frac{\mu_0 m}{4\pi r^3}\left\{2\cos\theta\,\hat{r} + \sin\theta\,\hat{\theta}\right\}
```

This has the same form as the field of an electric dipole. To write it without coordinates, use $`\vec{m} = m(\cos\theta\,\hat{r} - \sin\theta\,\hat{\theta})`$ and $`\vec{m}\cdot\hat{r} = m\cos\theta`$:

```math
\vec{B}_{\text{dip}}(\vec{r}) = \frac{\mu_0}{4\pi r^3}\left(3(\vec{m}\cdot\hat{r})\hat{r} - \vec{m}\right)
```

This formula neglects a $`\delta(\vec{r})`$ term at the origin.
