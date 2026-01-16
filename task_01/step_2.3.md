# Relaxation timescale

According to [1] the relaxation timescale is given by
$$
t_\text{relax} = \frac{v^2}{(\Delta v)^2}t_\text{cross},
$$
which we can simplify to:
$$
t_\text{relax} = \frac{N}{8\log{N}}t_\text{cross}.
$$
In order to get the crossing time $t_\text{cross}$ we use relation 
$$
t_\text{cross} = \frac{R}{v_c}.
$$
We then use the hints from the exercise sheet to arrive at
$$
t_\text{cross} = \frac{R_\text{hm}}{\sqrt{GM(R_\text{hm})/R_\text{hm}}},
$$
for which we enter the values $G=1$, $M(R_\text{hm}) = 23111110.102\:\text{M}_⊙$, and $R_\text{hm} = 0.18875\:\text{pa}$ in order to have
$$
t_\text{cross} = 2.545\cdot 10^{-4}\:\text{Myr}.
$$
Which in turn means that the relaxation time evaluates to
$$
t_\text{relax} = 1.470\cdot 10^{-1}\:\text{Myr}.
$$

# Influence of softening.
We expect that the softening has an influence on the relaxation timescale. Because during the calculations we have that we consider the mean deflection that particles experience when they are moving about. Now this deflection is very much dependent on the distance we between them. Therefore by having an arbitrary minimal distance we have that these calculations are not entirely accurate any more. We expect that when increasing the softening we are decreasing the deflections and therefore the relaxation timescale increases, i.e. the system becomes more collisionless.

# Citations
[1] Springel, Volker. (2014). High Performance Computing and Numerical Modelling. 43. 10.1007/978-3-662-47890-5_3.