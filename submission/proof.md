# Four outcomes of rank two cannot be algebraically fourfold unbiased

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

**Theorem.** In $\mathbb C^8$, four projective measurements with four outcomes of rank two each cannot satisfy algebraic fourfold unbiasedness. No pair of measurements is prescribed.

This addresses [PC-90446](https://github.com/OpenRSI-Foundation/physics-commons/issues/3537). It excludes the parameters of the four-setting, triple-unbiased example in [Designolle and Farkas, Appendix C, Eq. (C3)](https://arxiv.org/abs/2609.20728). [Titov, #4029](https://github.com/OpenRSI-Foundation/physics-commons/issues/4029) excluded the case with a real Hadamard pair in all ranks and derived local constraints for any outcome string. We use those local constraints and prove a new compatibility condition across strings at rank two. The existence question at larger parameters remains open.

## 1. Fix one outcome and obtain quaternionic coordinates

Suppose the fourfold equations hold. For any outcomes $A,B,C,D$ in distinct settings,
$$
 A\left(\sum_{(U,V,W)}UVW\right)A=6A/64,
$$
where all six permutations of $B,C,D$ occur. Summing over outcomes yields $A(BC+CB)A=2A/16$ and $ABA=A/4$, with the analogous equations under relabeling.

Fix $A$ and an isometry $V_A:\mathbb C^2\to\mathbb C^8$ onto its range. For every outcome $E$ of the other three measurements take $V_E=2EV_A$. These are isometries onto the respective ranges, and $V_A^*V_E=I/2$. For different settings among the other three, $2V_E^*V_F$ is unitary with Hermitian part $I/2$. With $c=1/2$ and $s=\sqrt3/2$, write
$$
 U=2V_B^*V_C=cI+isX,\quad V=2V_C^*V_D=cI+isY,\quad
 W=2V_D^*V_B=cI+isZ.
$$
Here $X,Y,Z$ are Hermitian involutions.

We recall the local argument of [#4029, Proposition 3](https://github.com/DTitovAI/physics-commons-research/blob/0b703eeb376765f5082c4ed144eb2c57084382eb/pc-90446-fourfold/proof.md). The fourfold equation compressed at $A$ gives $\operatorname{Re}(UV+VW+WU)=3c^2 I$, and the triple through $B,C,D$ gives $\operatorname{Re}(UVW)=cI$, with $\operatorname{Re}T=(T+T^*)/2$. Expansion gives
$$
 \{X,Y\}+\{Y,Z\}+\{Z,X\}=0,\qquad
 (XYZ-ZYX)/(2i)=I/\sqrt3. \tag{1}
$$
Multiplying the second identity by $X$ and taking traces gives $\operatorname{Tr}X=0$. Cyclic relabeling of $B,C,D$ gives the same result for $Y,Z$. Since the outcomes were arbitrary, **every** overlap between different settings among the other three belongs to the same real algebra
$$
 \mathbb H=\{a I+i\,\mathbf v\cdot\boldsymbol\sigma:a\in\mathbb R,\ \mathbf v\in\mathbb R^3\}
$$
with the Pauli matrices $\boldsymbol\sigma$. This is the quaternion algebra, with matrix adjoint as conjugation. Choose oriented imaginary units $i\sigma_x,-i\sigma_y,i\sigma_z$, so imaginary quaternions multiply by $xz=-x\cdot z+x\times z$.

Indeed, using the four isometries of the $B$ setting as a block basis, all the isometries of interest (including $V_A$) are columns of four quaternions. Their inner products are exactly the overlaps above. Each complete setting among $B,C,D$ gives a quaternionic orthonormal basis. We need only the single fixed outcome $A$ of the first setting.

## 2. Fix a second outcome and project away their span

Fix $B$ as well. By orthonormalizing the two columns, then completing the basis over $\mathbb H$, use coordinates
$$
 A=(1,0,0,0)^t,\qquad B=(1/2,\sqrt3/2,0,0)^t.
$$
Here and below letters for outcomes also denote the corresponding columns. Every $C_j$ and $D_l$ has the form
$$
 C_j=(1/2,x_j/2,u_j/\sqrt2)^t,\qquad
 D_l=(1/2,z_l/2,v_l/\sqrt2)^t, \tag{2}
$$
where $x_j,z_l$ are unit imaginary quaternions and $u_j,v_l$ are unit columns in $\mathbb H^2$. This follows from the fixed real parts and norms of the overlaps with $A,B$. Completeness gives
$$
 \sum_j x_j=\sum_l z_l=0,\qquad
 \sum_j u_j u_j^*=\sum_l v_l v_l^*=2 I_2.
$$
Orthogonality within the $C$ setting gives
$$
 u_j^*u_k=-(1-x_jx_k)/2\quad(j\ne k), \tag{3}
$$
and similarly for the $D$ setting.

For any cross pair omit the indices. Put $d=x\cdot z$, $q=u^*v$, $Q=C^*D=(1-xz)/4+q/2$ and $w=\operatorname{Im}Q$. We will use
$$
 |q|^2=1/2,\qquad \operatorname{Re}q=-d/2,\qquad
 (x-z)\cdot\operatorname{Im}q=\sqrt3 d/2,\qquad
 (x\times z)\cdot\operatorname{Im}q=-d^2/2. \tag{4}
$$

To verify (4), first $|Q|=1/2$ and $\operatorname{Re}Q=1/4$. The fourfold equation at $A$, grouping reversed cycles and multiplying the sum of the three real parts by 64, is
$$
 4\operatorname{Re}\big((1+\sqrt3 x)Q+(1+\sqrt3 z)\bar Q\big)
 +\operatorname{Re}\big((1-\sqrt3 x)(1+\sqrt3 z)\big)=3.
$$
Hence $(x-z)\cdot w=\sqrt3 d/4$. The triple $B,C,D$ gives
$$
 1=\operatorname{Re}\big((1+\sqrt3 x)Q(1-\sqrt3 z)\big)
 =(1+3d)/4-\sqrt3(x-z)\cdot w-3(x\times z)\cdot w.
$$
Thus $(x\times z)\cdot w=-1/4$. Now $q=2Q-(1-xz)/2$ gives the three linear identities in (4). Its norm squared is $4|Q|^2+|1-xz|^2/4-2\operatorname{Re}(Q\overline{(1-xz)})=1/2$.

For a unit column $u\in\mathbb H^2$ let $T(u)=2uu^*-I_2$. These traceless Hermitian matrices lie in a real space of dimension five (one free diagonal and a quaternionic off-diagonal), with inner product $\tfrac12\operatorname{Re}\operatorname{tr}(ST)$. Then
$$
 \langle T(u),T(v)\rangle=2|u^*v|^2-1.
$$
By (3) the Gram matrix of the $T(u_j)$ equals that of the $x_j$. Similarly the $T(v_l)$ have the Gram matrix of the $z_l$. By (4) their spans are orthogonal. Thus
$$
 \dim\operatorname{span}_{\mathbb R}\{x_j\}+\dim\operatorname{span}_{\mathbb R}\{z_l\}\le5.
$$
Swapping the last two settings if needed, the $x_j$ span at most a plane. Four unit vectors in a plane summing to zero form opposite pairs. Indeed, if the sum of the first two is nonzero, those two are uniquely determined up to order by the sum and unit lengths, and the same applies to the negatives of the other two. A zero sum of the first two already gives the pairing. Relabel so $x_1=p,x_2=-p,x_3=p',x_4=-p'$.

## 3. Opposite pairs force perpendicularity

We prove $x_j\cdot z_l=0$ for every cross pair. If the $x_j$ span a line, each vector occurs twice. For equal vectors (3) gives opposite columns $u_j,u_k$, so the real-part equation in (4) gives $x_j\cdot z_l=0$.

Now suppose $p,p'$ are independent with span $E$. Fix $l$, write $v=v_l$, $z=z_l$ and set
$$
 a=u_1^*v,\quad b=u_2^*v,\quad
 h=a+b,\quad t=a-b,\quad t'=p'p\,t.
$$
Since $u_1,u_2$ are orthonormal by (3), expanding $u_3,u_4$ in this basis gives
$$
 u_3^*v=(-h+t')/2,\qquad u_4^*v=(-h-t')/2.
$$
By (4), $h$ is imaginary. Write $\tau=\operatorname{Im}t$, $\tau'=\operatorname{Im}t'$. The four equal norms in (4) give
$$
 |h|^2+|t|^2=2,\qquad h\cdot\tau=h\cdot\tau'=0. \tag{5}
$$
Adding and subtracting (4) for $p,-p$ gives, with $d=p\cdot z$,
$$
 \begin{gathered}
 \operatorname{Re}t=-d,\qquad p\cdot\tau=z\cdot h,\qquad p\cdot h-z\cdot\tau=\sqrt3 d,\\
 (p\times z)\cdot h=0,\qquad (p\times z)\cdot\tau=-d^2.
 \end{gathered} \tag{6}
$$
The same relations hold for $p',t',\tau',-h$ replacing $p,t,\tau,h$.

We show that $|h|^2$ is one of $0,1,3/2$, and the value 1 forces $z\perp E$.

**Case $h\ne0$, $z\notin E$.** By (6) and its primed version, $h$ is parallel to $z$, say $h=\alpha z$. Then $\tau,\tau'$ are perpendicular to $z$ by (5), so $(\alpha-\sqrt3)p\cdot z=0$ and $(-\alpha-\sqrt3)p'\cdot z=0$. Since $|\alpha|\le\sqrt2$, $z\perp E$. Equations (6) give $\operatorname{Re}t=0$, $p\cdot\tau=\alpha$ and $(p\times z)\cdot\tau=0$. Thus $\tau=\alpha p$ and (5) yields $|h|^2=1$.

**Case $h\ne0$, $z\in E$.** We have $p\times z\ne0$, since otherwise the last equation of (6) fails. Therefore $h\in E$. The component of $\tau'$ in $E$ is a rotation of the component of $\tau$ in $E$ through an angle different from $0,\pi$ modulo $2\pi$. Indeed $p'p=-p'\cdot p+p'\times p$ is a unit quaternion with nonzero imaginary part normal to $E$. Left multiplication preserves $E$, acting there by a scalar multiple of the identity plus a nonzero multiple of a quarter-turn. It also preserves the complementary real plane spanned by 1 and the normal. By (5), both components in $E$ are perpendicular to the same nonzero $h$. They must vanish.

It follows from (6) that $z\cdot h=0$ and $p\cdot h=\sqrt3 d$. Since $p,z,h$ lie in $E$ with $|p|=|z|=1$,
$$
 (1-d^2)|h|^2=3d^2.
$$
Also $\tau$ is normal to $E$, hence $|\tau|^2=d^4/(1-d^2)$ by (6). Thus $|t|^2=d^2/(1-d^2)=|h|^2/3$. Equation (5) gives $|h|^2=3/2$.

Finally restore the index $l$ to $h_l=(u_1+u_2)^*v_l$. Completeness gives $\sum_l |h_l|^2=4$ and $\sum_l h_l=0$, the latter by orthogonality of the first row of (2) to the bottom rows. The only possibilities for the four squared lengths are
$$
 (1,1,1,1)\quad\text{or}\quad(3/2,3/2,1,0)
$$
up to order. The second is impossible since the two longer vectors lie in $E$ and the single unit vector is normal to $E$. In the first case all $z_l$ are normal to $E$. This completes the perpendicularity proof.

## 4. Contradiction

Keep $A$ and its isometry fixed. For any selected $B,C,D$, Section 3 proves that the imaginary parts of $2V_B^*V_C$ and $2V_B^*V_D$ are perpendicular. We may apply the proof with $C$ or $D$ as the second fixed outcome. Their coordinate changes on the left preserve all quaternionic inner products. Reversing an overlap just negates its imaginary part. Thus the three imaginary directions in $U,V,W$ are pairwise perpendicular. The Pauli relations imply that $X,Y,Z$ anticommute in pairs. Then $(XYZ-ZYX)/(2i)=XYZ/i$ squares to $I$, contradicting (1), whose right side squares to $I/3$.
