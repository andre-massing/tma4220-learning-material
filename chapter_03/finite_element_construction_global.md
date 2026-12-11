# Construction of global finite element spaces

Having constructed finite elements $(T, \mathcal{P}, \Sigma)$ on a single element $T$, we
now carry out the remaining two steps of the construction: we subdivide the domain
$\Omega$ into elements, and we patch the local spaces together into a global finite
element space. We begin with the subdivision.

(ssec:meshes)=
## Meshes

In one dimension, a mesh of $\Omega = (a, b)$ was simply given by a set of nodes
$a = x_0 < x_1 < \ldots < x_N = b$, and the elements were the subintervals
$[x_{l}, x_{l+1}]$. In several dimensions, the elements can take many shapes, and we
first formulate the notion of a mesh without committing to a particular one. Throughout,
$\Omega \subset \mathbb{R}^d$ is a bounded Lipschitz domain whose boundary $\partial \Omega$
is piecewise $C^1$. The Lipschitz condition excludes, for instance, domains with slits or
domains touching themselves in a single point, for which a function in $H^1(\Omega)$ can
take different values on the two sides of a part of the boundary. It is also the
assumption under which the trace theorem, {prf:ref}`thm:trace-spaces`, holds. If
$\partial \Omega$ is polyhedral, $\overline{\Omega}$ can be covered exactly by elements with
flat sides; otherwise, the elements touching the boundary need curved sides, as in
[](#fig-general-mesh-facets).

```{prf:definition} Mesh
:label: def:mesh

A **mesh** of $\Omega$ is a finite collection $\mathcal{T}_h = \{T\}$ of **elements**
$T \subset \mathbb{R}^d$, where each $T$ is a closed, bounded and connected $C^1$
polyhedron with non-empty interior $\mathring{T}$, as in
{prf:ref}`def:ciarlet-finite-element`, such that

i) the elements cover the closure of the domain,

   $$
   \bigcup_{T \in \mathcal{T}_h} T = \overline{\Omega};
   $$

ii) the elements do not overlap,

   $$
   \mathring{T} \cap \mathring{T}' = \emptyset
   \quad \forall\, T, T' \in \mathcal{T}_h, \; T \neq T'.
   $$

For $T \in \mathcal{T}_h$, we denote by $h_T := \operatorname{diam}(T)$ the **diameter**
of $T$, and by

$$
h := \max_{T \in \mathcal{T}_h} h_T
$$ (eq:mesh-size)

the **mesh size** of $\mathcal{T}_h$, which explains the subscript $h$.
```

Two elements of a mesh can only meet along their boundaries. Where they meet in a set of
dimension $d - 1$, functions defined elementwise will have to be "glued together", and
these sets therefore deserve a name of their own. We write $|F|_{d-1}$ for the
$(d-1)$-dimensional measure (length for $d = 2$, area for $d = 3$) of a set $F$.

```{prf:definition} Facets and skeleton of a mesh
:label: def:mesh-facets

Let $\mathcal{T}_h = \{T_1, \ldots, T_N\}$ be a mesh of $\Omega$.

i) For two distinct elements $T_i, T_j \in \mathcal{T}_h$, the set

$$
F_{i,j} := \partial T_i \cap \partial T_j
$$

is called an **interior facet** if $|F_{i,j}|_{d-1} > 0$. It is equipped with the
unit normal $\mathbf{n}_{i,j}$ pointing outwards relative to $T_i$.

ii) For an element $T_i \in \mathcal{T}_h$, the set

$$
F_i := \partial T_i \cap \partial \Omega
$$

is called an **exterior facet** if $|F_i|_{d-1} > 0$. (Not to be confused with the face
$F_i$ opposite the vertex $a_i$ of a single simplex in {prf:ref}`def:simplex`; the
meaning will always be clear from the context.) It is equipped with the unit
normal $\mathbf{n}_i$ pointing outwards relative to $T_i$, which is also the outward
unit normal of $\Omega$.

We collect the interior facets in $\mathcal{F}_h^{\mathrm{int}}$, the exterior facets in
$\mathcal{F}_h^{\mathrm{ext}}$, and set
$\mathcal{F}_h := \mathcal{F}_h^{\mathrm{int}} \cup \mathcal{F}_h^{\mathrm{ext}}$.
The union of all facets

$$
\Gamma_h := \bigcup_{F \in \mathcal{F}_h} F
$$ (eq:mesh-skeleton)

is called the **skeleton** of the mesh, and
$\Gamma_h^{\mathrm{int}} := \bigcup_{F \in \mathcal{F}_h^{\mathrm{int}}} F$ its
**interior skeleton**.
```

As sets, $F_{i,j} = F_{j,i}$, but the two carry opposite normals,
$\mathbf{n}_{j,i} = -\mathbf{n}_{i,j}$. The normals are well defined almost everywhere on a
facet, since the boundary of a $C^1$ polyhedron is piecewise $C^1$. Moreover,
$\partial T_i \cap \partial T_j = T_i \cap T_j$, since the interiors of $T_i$ and $T_j$
are disjoint, so an interior facet is precisely the set where the two elements meet.

Since the elements cover $\overline{\Omega}$ without overlapping, every point of
$\partial T_i$ either lies on $\partial \Omega$ or belongs to some other element $T_j$.
Consequently, the boundary of each element can be partitioned into a collection of
interior facets and a (possibly empty) collection of exterior facets,

$$
\partial T_i
= \bigcup_{j \,:\, F_{i,j} \in \mathcal{F}_h^{\mathrm{int}}, F_{i,j}\subset \partial T_i} F_{i,j}
\;\cup\; F_i,
$$ (eq:element-boundary-facets)

where $F_i$ is omitted if $T_i$ does not touch $\partial \Omega$ in a set of positive
measure, and where the facets overlap only in sets of vanishing $(d-1)$-dimensional
measure. Strictly speaking, {eq}`eq:element-boundary-facets` holds only up to such sets,
for instance a single vertex that $T_i$ shares with an element which is not a neighbor
across a facet, but this is all that matters once we integrate over $\partial T_i$. In the
same sense, the skeleton {eq}`eq:mesh-skeleton` coincides with
$\bigcup_{T \in \mathcal{T}_h} \partial T$.

```{figure} figures/general-mesh-facets.svg
:label: fig-general-mesh-facets
:alt: A non-convex domain Omega, with a notch in its bottom boundary and two curved boundary parts, partitioned into four elements T_1 to T_4. T_1 on the left is a pentagon whose two slanted left edges, bottom and top edges form the magenta exterior facet F_1 with outward normal n_1. Its right edge carries a hanging node, marked orange, and is split into the cyan interior facets F_1,2 and F_1,3 with normals n_1,2 and n_1,3 pointing out of T_1. T_3 and T_4 meet along a curved cyan interior facet F_3,4 with normal n_3,4 pointing out of T_3.
:width: 75%

A general mesh of a non-convex domain $\Omega$ with partly curved boundary, with four elements $T_1, \ldots, T_4$.
Cyan: some interior facets $F_{i,j}$ with their normals $\mathbf{n}_{i,j}$ (orange), pointing
outwards relative to $T_i$. Magenta: the exterior facet $F_1 = \partial T_1 \cap \partial \Omega$
with its outward normal $\mathbf{n}_1$. Elements may have curved sides, as long as
their boundary is piecewise $C^1$, like the facet $F_{3,4}$. The orange dot is a hanging
node: it splits the right side of $T_1$ into the two facets $F_{1,2}$ and $F_{1,3}$, neither
of which is a full side of $T_1$.
```

### Simplicial meshes

In this course, we work almost exclusively with meshes made of triangles ($d = 2$) and
tetrahedra ($d = 3$).

```{prf:definition} Simplicial mesh
:label: def:simplicial-mesh

A mesh $\mathcal{T}_h$ of $\Omega \subset \mathbb{R}^d$ is called **simplicial** if every
element $T \in \mathcal{T}_h$ is a regular $d$-simplex in the sense of
{prf:ref}`def:simplex`.
```

As a finite union of simplices is a polyhedron, a simplicial mesh can only cover a
polyhedral domain exactly. Whenever we use simplicial meshes, we therefore assume that
$\Omega$ is a polygon ($d = 2$) or a polyhedron ($d = 3$). Curved domains are first
approximated by polyhedral ones, or treated with curved elements along the boundary; we
will not discuss either here.

In general, a facet of the mesh need not be a face of the elements it
separates. If a vertex of one
triangle lies in the middle of an edge of a neighboring triangle, a so-called
**hanging node**, then this edge is split into two interior facets, each of which is
only a part of the edge. Such meshes arise naturally from local refinement, but they
complicate the construction of continuous finite element spaces. For the simplicial
meshes used in this course, we will exclude them by the conformity condition below.

```{prf:definition} Conforming simplicial mesh
:label: def:conforming-simplicial-mesh

A simplicial mesh $\mathcal{T}_h$ is called **conforming** if for any two distinct
elements $T, T' \in \mathcal{T}_h$ the intersection $T \cap T'$ is either empty or a
common $m$-face of $T$ and $T'$ for some $0 \leqslant m \leqslant d - 1$.
```

```{figure} figures/conforming-vs-nonconforming.svg
:label: fig-conforming-vs-nonconforming
:alt: Two triangulations of a square. Left, non-conforming: a large lower-left triangle T_1 and two smaller triangles T_2 and T_3, whose common vertex, marked orange, lies in the middle of the diagonal of T_1; the diagonal is drawn in cyan. Right, conforming: the large triangle is bisected as well, giving four triangles T_1 to T_4 that meet at the centre of the square.
:width: 70%

Left: a non-conforming simplicial mesh. The vertex shared by $T_2$ and $T_3$ is a hanging
node (orange) in the middle of a side of $T_1$, so $T_1 \cap T_2$ is only part of a side of
$T_1$, and the diagonal splits into the two facets $F_{1,2}$ and $F_{1,3}$ (cyan). Right:
bisecting $T_1$ as well gives a conforming mesh, in which any two triangles share a full
side, a single vertex, or nothing.
```

In words, two triangles of a conforming mesh are either disjoint, or they share exactly
one vertex, or they share exactly one complete edge. The mesh with a hanging node on the left of
[](#fig-conforming-vs-nonconforming) is therefore not conforming. For a conforming
simplicial mesh, the facets of {prf:ref}`def:mesh-facets` are precisely the
$(d-1)$-faces of the elements: every interior facet is a common facet of exactly two
elements, and every exterior facet is a facet of exactly one element. Unless stated
otherwise, all simplicial meshes in the following are assumed to be conforming.

Every regular $d$-simplex $T = \operatorname{conv}\{a_0, \ldots, a_d\}$ is the image of
the **reference simplex** $\widehat{T} := \operatorname{conv}\{0, e_1, \ldots, e_d\}$ under
the affine map

$$
F_T : \widehat{T} \to T, \qquad
F_T(\widehat{x}) = B_T \widehat{x} + a_0, \qquad
B_T = [\, a_1 - a_0, \; \ldots, \; a_d - a_0 \,],
$$ (eq:affine-map-simplex)

which is invertible by {prf:ref}`def:simplex`. This is why simplicial meshes are also
called **affine meshes**, and it is the key to transferring computations, and later
estimates, from $T$ to the single element $\widehat{T}$.

(ssec:global-fe-spaces)=
## Global finite element spaces

We now carry out the last step of the construction. Let $\mathcal{T}_h$ be a mesh of
$\Omega$, and suppose that on every element $T \in \mathcal{T}_h$ we are given a finite
element $(T, \mathcal{P}_T, \Sigma_T)$ in the sense of {prf:ref}`def:ciarlet-finite-element`,
with scalar-valued shape functions, $\Sigma_T = \{\sigma_{T,1}, \ldots, \sigma_{T,n_{\mathrm{sh}}}\}$
and nodal basis $\{\theta_{T,1}, \ldots, \theta_{T,n_{\mathrm{sh}}}\}$. In practice, all these
elements are affine equivalent copies of one reference element in the sense of
{prf:ref}`def:affine-equivalence`, for instance the $\mathbb{P}_k$ Lagrange element of
{prf:ref}`def:pk-simplex` on every simplex of a simplicial mesh.

### The broken finite element space

The simplest way to build a global space from the local ones is to take all of them at
once, without relating the pieces on different elements to each other.

```{prf:definition} Broken finite element space
:label: def:broken-fe-space

The **broken finite element space** associated with $\mathcal{T}_h$ and the local finite
elements $(T, \mathcal{P}_T, \Sigma_T)$ is

$$
V_h^{\mathrm{dc}} := \{ v_h \in L^2(\Omega) \;:\; \text{for every } T \in \mathcal{T}_h
\text{ there is } v_T \in \mathcal{P}_T \text{ with } v_h = v_T \text{ a.e. on } T \}.
$$ (eq:broken-fe-space)

For the $\mathbb{P}_k$ Lagrange element on a simplicial mesh, we write
$\mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h) := V_h^{\mathrm{dc}}$.
```

As an element of $L^2(\Omega)$, a function $v_h \in V_h^{\mathrm{dc}}$ is only determined up
to sets of measure zero, in particular up to the skeleton $\Gamma_h$. The pieces $v_T$, on
the other hand, are shape functions defined on the closed elements, and they are uniquely
determined by $v_h$, since all shape functions we consider are continuous on $T$. We also
write $v_h|_T$ for $v_T$ when no confusion can arise. On a facet $F_{i,j}$, the function $v_h$ thus has *two*
values, $v_{T_i}|_{F_{i,j}}$ and $v_{T_j}|_{F_{i,j}}$, which in general do not coincide.

The pieces $v_T$ can be chosen independently of each other, so the map
$v_h \mapsto (v_T)_{T \in \mathcal{T}_h}$ identifies $V_h^{\mathrm{dc}}$ with the direct sum
$\bigoplus_{T \in \mathcal{T}_h} \mathcal{P}_T$. Consequently,

$$
\dim V_h^{\mathrm{dc}} = \sum_{T \in \mathcal{T}_h} \dim \mathcal{P}_T .
$$

The degrees of freedom of $V_h^{\mathrm{dc}}$ are inherited from the local ones as well.
Every local degree of freedom $\sigma \in \Sigma_T$ defines a linear functional on the
whole of $V_h^{\mathrm{dc}}$ by acting on the piece belonging to $T$,

$$
V_h^{\mathrm{dc}} \ni v_h \mapsto \sigma(v_T),
$$

and we collect these functionals in

$$
\Sigma_h^{\mathrm{dc}} := \bigcup_{T \in \mathcal{T}_h} \{ v_h \mapsto \sigma(v_T) \;:\; \sigma \in \Sigma_T \}.
$$ (eq:broken-dofs)

By the local unisolvence, a function $v_h \in V_h^{\mathrm{dc}}$ vanishes if and only if all
its degrees of freedom vanish. As the number of these functionals equals
$\dim V_h^{\mathrm{dc}}$, $\Sigma_h^{\mathrm{dc}}$ is a basis of the dual space of
$V_h^{\mathrm{dc}}$. The corresponding basis of $V_h^{\mathrm{dc}}$ consists of the local
nodal basis functions $\theta_{T,i}$, each extended by zero outside of $T$.

Note that the union in {eq}`eq:broken-dofs` is *disjoint*. Take, for instance, two
triangles $T$ and $T'$ with a common vertex $a$, each carrying the $\mathbb{P}_1$ Lagrange
element. Then $v_h \mapsto v_T(a)$ and $v_h \mapsto v_{T'}(a)$ are two different
functionals on $V_h^{\mathrm{dc}}$, since they evaluate two different pieces of $v_h$.
The space $V_h^{\mathrm{dc}}$ is thus very easy to construct, but its functions are in general
discontinuous across the facets, and we will see in {prf:ref}`lem:gluing` that such
functions are not in $H^1(\Omega)$. To obtain a subspace of $H^1(\Omega)$, we have to
glue the pieces together.

### Identifying degrees of freedom

The gluing is done through the degrees of freedom. For all finite elements we consider,
each local degree of freedom is naturally **associated with a geometric entity** of the
element: a vertex, an edge, a face, or the element itself. For the Lagrange elements, the
degree of freedom $p \mapsto p(x)$ is associated with the lowest-dimensional face of $T$
that contains the node $x$; for the cubic Hermite element of
{prf:ref}`def:p3-hermite-triangle`, the point values and the gradient values at a vertex
are all associated with that vertex.

Geometric entities on the boundary of an element are shared with other elements. The
idea is now to declare two local degrees of freedom $\sigma \in \Sigma_T$ and
$\sigma' \in \Sigma_{T'}$ on two elements sharing an entity as *the same* global degree of
freedom, written $\sigma \sim \sigma'$, whenever they are associated with this entity and
"measure the same quantity" there, for instance the value at the same point. For the
elements we consider, $\sim$ is an equivalence relation; in general, one takes the
equivalence relation generated by these pairwise identifications. We then only
keep those functions in $V_h^{\mathrm{dc}}$ whose pieces agree in all identified degrees of
freedom,

$$
V_h := \{ v_h \in V_h^{\mathrm{dc}} \;:\; \sigma(v_T) = \sigma'(v_{T'})
\text{ whenever } \sigma \in \Sigma_T, \; \sigma' \in \Sigma_{T'}, \; \sigma \sim \sigma' \}.
$$ (eq:glued-fe-space)

On $V_h$, two identified functionals take the same value, so they define one and the same
**global degree of freedom**, and the set $\Sigma_h$ of global degrees of freedom consists
of the equivalence classes of $\Sigma_h^{\mathrm{dc}}$ under $\sim$. For an implementation,
the identification is recorded in the **local-to-global map**, which assigns to the $i$-th
local degree of freedom of the element $T$ the index of the global degree of freedom it
belongs to. Note that this map has to be built from the geometry, not from the local
numbering: for the $\mathbb{P}_3$ element, for instance, the two nodes on an edge shared by
$T$ and $T'$ may appear in opposite order in the local numberings of $T$ and $T'$, and
must be matched by their position.

The definition {eq}`eq:glued-fe-space` does not by itself guarantee that the resulting
space is useful. Two things have to be checked for each concrete element: that $\Sigma_h$
is unisolvent on $V_h$, so that $\dim V_h = \# \Sigma_h$ and $V_h$ has a global nodal
basis, and that agreement in the shared degrees of freedom actually makes the functions
in $V_h$ regular enough, for instance continuous. We now do this for the Lagrange elements.

### Example: Lagrange elements on simplicial meshes

Let $\mathcal{T}_h$ be a conforming simplicial mesh, and equip every $T \in \mathcal{T}_h$
with the $\mathbb{P}_k$ Lagrange element of {prf:ref}`def:pk-simplex`, $k \geqslant 1$. Its
local degrees of freedom are the point evaluations at the principal lattice
$\mathcal{L}_k(T)$. The barycentric coordinates of a point $x \in \mathcal{L}_k(T)$ tell us
which face it belongs to: if exactly $m + 1$ of them are non-zero, then $x$ lies in the
relative interior of the $m$-face spanned by the corresponding vertices. The lattice points
in the relative interior of a given $m$-face thus correspond to the ways of writing $k$ as a
sum of $m + 1$ positive integers $k\lambda_i$, and there are exactly $\binom{k-1}{m}$ of them. For triangles, this means that the
$\mathbb{P}_1$ element has one node per vertex, the $\mathbb{P}_2$ element one node per
vertex and one per edge, and the $\mathbb{P}_3$ element one node per vertex, two per edge
and one in the interior of the triangle.

The key observation is that the lattice points on a face only depend on the face, not on
the simplex it belongs to.

```{prf:lemma} Principal lattices on faces
:label: lem:principal-lattice-faces

Let $T$ be a regular $d$-simplex and let $S$ be an $m$-face of $T$, $0 \leqslant m \leqslant d$.
Then

$$
\mathcal{L}_k(T) \cap S = \mathcal{L}_k(S),
$$

where $\mathcal{L}_k(S)$ denotes the principal lattice of order $k$ of the $m$-simplex
$S$, that is, the set of points of $S$ whose barycentric coordinates with respect to the
vertices of $S$ are integer multiples of $1/k$; for $m = 0$, it is the vertex $S$ itself.
```

```{prf:proof}
Number the vertices of $T$ such that $S = \operatorname{conv}\{a_0, \ldots, a_m\}$. A point
$x \in T$ with barycentric coordinates $\lambda_0, \ldots, \lambda_d$ lies in $S$ if and
only if $\lambda_{m+1} = \ldots = \lambda_d = 0$, and then $x = \sum_{i=0}^m \lambda_i a_i$
with $\sum_{i=0}^m \lambda_i = 1$. Hence $\lambda_0, \ldots, \lambda_m$ are precisely the
barycentric coordinates of $x$ with respect to the vertices of $S$, and they are integer
multiples of $1/k$ if and only if all barycentric coordinates of $x$ with respect to $T$
are.
```

If two elements $T, T'$ of a conforming simplicial mesh meet, they meet in a common face
$S = T \cap T'$, and by {prf:ref}`lem:principal-lattice-faces` they see the same lattice
points on it, $\mathcal{L}_k(T) \cap S = \mathcal{L}_k(S) = \mathcal{L}_k(T') \cap S$. This
is what makes the following identification possible: we identify two local degrees of
freedom if they evaluate at the same point of $\overline{\Omega}$. The global degrees of
freedom are then the evaluations at the **global nodes**

$$
\mathcal{L}_k(\mathcal{T}_h) := \bigcup_{T \in \mathcal{T}_h} \mathcal{L}_k(T),
$$ (eq:global-lagrange-nodes)

and {eq}`eq:glued-fe-space` becomes

$$
\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h) := \{ v_h \in \mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h) \;:\;
v_T(x) = v_{T'}(x) \;\; \forall\, x \in \mathcal{L}_k(T) \cap \mathcal{L}_k(T'), \;
\forall\, T, T' \in \mathcal{T}_h \}.
$$ (eq:continuous-lagrange-space)

Every global node lies in the relative interior of exactly one $m$-face of the mesh, for
some $0 \leqslant m \leqslant d$, and every such face carries $\binom{k-1}{m}$ nodes. The
number of global degrees of freedom is therefore $\sum_{m=0}^{d} N_m \binom{k-1}{m}$, where
$N_m$ is the number of **$m$-faces of the mesh**, that is, of distinct $m$-faces of its
elements, each counted once no matter how many elements share it. For the conforming mesh on the right of
[](#fig-conforming-vs-nonconforming), with $5$ vertices, $8$ edges and $4$ triangles, this
gives $5$, $13$ and $25$ global degrees of freedom for $k = 1, 2, 3$.

```{prf:theorem} The continuous Lagrange space
:label: thm:continuous-lagrange-space

Let $\mathcal{T}_h$ be a conforming simplicial mesh of $\Omega$ and $k \geqslant 1$. Then

i) every $v_h \in \mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)$ is continuous, that is, $v_T(x) = v_{T'}(x)$
   for all $x \in T \cap T'$ and all $T, T' \in \mathcal{T}_h$, so that $v_h$ has a
   representative in $C^0(\overline{\Omega})$;

ii) the global degrees of freedom are unisolvent: the map

$$
\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h) \ni v_h \mapsto
\big( v_h(x) \big)_{x \in \mathcal{L}_k(\mathcal{T}_h)} \in \mathbb{R}^{N_h},
\qquad N_h := \# \mathcal{L}_k(\mathcal{T}_h),
$$

   is an isomorphism. In particular, $\dim \mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h) = N_h$, and
   there is a unique **global nodal basis** $\{\varphi_x\}_{x \in \mathcal{L}_k(\mathcal{T}_h)}$
   with $\varphi_x(y) = \delta_{xy}$ for all $x, y \in \mathcal{L}_k(\mathcal{T}_h)$.
```

```{prf:proof}
i) Let $T \neq T'$ with $S := T \cap T' \neq \emptyset$. As the mesh is conforming, $S$ is a
common $m$-face of $T$ and $T'$ for some $0 \leqslant m \leqslant d - 1$. For $m = 0$, $S$
is a common vertex, which is a lattice point of both elements, and $v_T = v_{T'}$ on $S$
by {eq}`eq:continuous-lagrange-space`. For $m \geqslant 1$, write
$S = \operatorname{conv}\{b_0, \ldots, b_m\}$ and parametrize $S$ by the affine map
$G(y) = b_0 + \sum_{j=1}^m y_j (b_j - b_0)$ on the reference $m$-simplex. Since the
composition of a polynomial of degree at most $k$ with an affine map is again a polynomial
of degree at most $k$, both $v_T \circ G$ and $v_{T'} \circ G$ belong to
$\mathbb{P}_k(\mathbb{R}^m)$. By {prf:ref}`lem:principal-lattice-faces` and
{eq}`eq:continuous-lagrange-space`, $v_T$ and $v_{T'}$ coincide on
$\mathcal{L}_k(S) = \mathcal{L}_k(T) \cap S = \mathcal{L}_k(T') \cap S$, so the difference
$v_T \circ G - v_{T'} \circ G$ vanishes on the principal lattice of the reference
$m$-simplex, which $G$ maps onto $\mathcal{L}_k(S)$, as affine maps preserve barycentric
coordinates. By the unisolvence of the $\mathbb{P}_k$ Lagrange element in dimension $m$,
{prf:ref}`thm:pk-simplex-unisolvence`, it vanishes identically, that is, $v_T = v_{T'}$ on
$S$. Hence $\tilde{v}_h(x) := v_T(x)$ for $x \in T$ is well defined on $\overline{\Omega}$. Its
restriction to each of the finitely many closed sets $T$ is continuous, so
$\tilde{v}_h \in C^0(\overline{\Omega})$, and $\tilde{v}_h = v_h$ almost everywhere.

ii) The map is linear. It is injective: if $v_h(x) = 0$ for all global nodes, then each
$v_T$ vanishes on $\mathcal{L}_k(T)$, so $v_T = 0$ by the local unisolvence. It is
surjective: given values $(c_x)_{x \in \mathcal{L}_k(\mathcal{T}_h)}$, let $v_T \in \mathbb{P}_k(T)$
be the unique polynomial with $v_T(x) = c_x$ for all $x \in \mathcal{L}_k(T)$. Then
$v_T(x) = c_x = v_{T'}(x)$ for every common lattice point of $T$ and $T'$, so the function
$v_h$ with pieces $v_T$ belongs to $\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)$ and has the values
$c_x$. The basis function $\varphi_x$ is the preimage of the $x$-th unit vector.
```

The proof also shows how the global basis function $\varphi_x$ is assembled from local
ones: on every element $T$ containing $x$, it coincides with the local nodal basis function
belonging to $x$, and it vanishes on all other elements. Its support is therefore the
union of the elements containing $x$, as for the hat functions in one dimension.

Conformity of the mesh was essential in part i). Consider the non-conforming mesh on the
left of [](#fig-conforming-vs-nonconforming) with $k = 1$. The hanging node is a vertex of
$T_2$ and $T_3$, but not of $T_1$. On the facet $F_{1,2}$, the identification therefore only
forces $v_{T_1}$ and $v_{T_2}$ to agree at the one endpoint which is a vertex of both
elements, while $v_{T_2}$ can take any value at the hanging node. The two linear functions
then in general differ on $F_{1,2}$, and the resulting function is discontinuous.

```{prf:remark} The fully discontinuous Lagrange space
:label: rem:discontinuous-lagrange-space

In the broken space $\mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h)$, no degrees of freedom are
identified, even if they are associated with the same geometric entity and evaluate at
the same point. A vertex shared by $n$ triangles thus carries $n$ independent degrees of
freedom, one for each element, and

$$
\dim \mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h) = \# \mathcal{T}_h \cdot \dim \mathbb{P}_k(\mathbb{R}^d).
$$

For the conforming mesh of [](#fig-conforming-vs-nonconforming), this gives $12$, $24$
and $40$ degrees of freedom for $k = 1, 2, 3$, compared with $5$, $13$ and $25$ for
$\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)$. Its functions are in general discontinuous across
every facet, so $\mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h) \not\subset H^1(\Omega)$. Such
spaces are nevertheless very useful: they are the basis of the **discontinuous Galerkin
methods**, which impose the coupling between elements weakly, through additional facet
integrals in the variational formulation.
```

### The gluing lemma

It remains to understand which piecewise smooth functions belong to $H^1(\Omega)$. For a
mesh $\mathcal{T}_h$ as in {prf:ref}`def:mesh`, we call $v : \Omega \to \mathbb{R}$
**piecewise $C^1$**, and write $v \in C^1(\mathcal{T}_h)$, if for every $T \in \mathcal{T}_h$
the restriction $v|_{\mathring{T}}$ extends to a function $v_T \in C^1(T)$. Every broken
finite element space with polynomial shape functions, in particular
$\mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h)$, is contained in $C^1(\mathcal{T}_h)$. For such
functions, we denote by $\nabla_h v$ the **broken gradient**, defined by
$(\nabla_h v)|_{\mathring{T}} := \nabla v_T$ on every element.

```{prf:definition} Jump across a facet
:label: def:facet-jump

Let $v \in C^1(\mathcal{T}_h)$ and let $F_{i,j} \in \mathcal{F}_h^{\mathrm{int}}$ be an interior
facet. The **jump** of $v$ across $F_{i,j}$ is the function

$$
[v]_{F_{i,j}} := v_{T_i}|_{F_{i,j}} - v_{T_j}|_{F_{i,j}} .
$$ (eq:facet-jump)
```

Interchanging the roles of $T_i$ and $T_j$ changes the sign of both the jump and the
normal, so the product $[v]_{F_{i,j}} \mathbf{n}_{i,j} = [v]_{F_{j,i}} \mathbf{n}_{j,i}$ does
not depend on the order of the two elements. In particular, the condition $[v]_F = 0$ is
independent of that order.

```{prf:lemma} Gluing lemma
:label: lem:gluing

Let $\mathcal{T}_h$ be a mesh of $\Omega$ and $v \in C^1(\mathcal{T}_h)$. Then the following
statements are equivalent:

i) $v \in H^1(\Omega)$;

ii) $[v]_F = 0$ almost everywhere on $F$, for every interior facet $F \in \mathcal{F}_h^{\mathrm{int}}$.

In this case, the weak gradient of $v$ is the broken gradient, $\nabla v = \nabla_h v$.

Moreover, if $v$ is continuous on $\Omega$, that is, $v_T(x) = v_{T'}(x)$ for all
$x \in T \cap T' \cap \Omega$ and all $T, T' \in \mathcal{T}_h$, then i) and ii) hold.
Conversely, if ii) holds and around every $x \in \Omega$ the elements containing $x$ are
connected through facets containing $x$, as is the case for conforming simplicial meshes,
then $v$ is continuous on $\Omega$.
```

```{prf:proof}
**Step 1: An integration by parts formula.** Since each $v_T$ is continuous on the
compact set $T$, $v$ is bounded and thus in $L^2(\Omega)$, and the same holds for
$\nabla_h v$. Let $\phi \in C^{\infty}_c(\Omega)$ and $l \in \{1, \ldots, d\}$. As the
skeleton has measure zero, we can split the integral over $\Omega$ into integrals over
the elements, and apply the divergence theorem on each of them,

$$
\int_{\Omega} v \, \partial_l \phi \,\mathrm{d}x
= \sum_{T \in \mathcal{T}_h} \int_{T} v_T \, \partial_l \phi \,\mathrm{d}x
= \sum_{T \in \mathcal{T}_h} \Big( - \int_{T} \partial_l v_T \, \phi \,\mathrm{d}x
+ \int_{\partial T} v_T \, \phi \, n_{T,l} \,\mathrm{d}s \Big),
$$

where $\mathbf{n}_T$ is the outward unit normal of $T$. By
{eq}`eq:element-boundary-facets`, each $\partial T_i$ splits into the interior facets
$F_{i,j}$, on which $\mathbf{n}_{T_i} = \mathbf{n}_{i,j}$, and possibly an exterior facet,
on which $\phi = 0$. Every interior facet appears twice in the sum, once from $T_i$ with
normal $\mathbf{n}_{i,j}$, and once from $T_j$ with normal $\mathbf{n}_{j,i} = -\mathbf{n}_{i,j}$.
Collecting the two contributions, we obtain

$$
\int_{\Omega} v \, \partial_l \phi \,\mathrm{d}x
= - \int_{\Omega} (\nabla_h v)_l \, \phi \,\mathrm{d}x
+ \sum_{F \in \mathcal{F}_h^{\mathrm{int}}} \int_{F} [v]_F \, n_{F,l} \, \phi \,\mathrm{d}s,
$$ (eq:gluing-ibp)

where every interior facet is counted once, with an arbitrary but fixed choice of the
order of its two elements, which fixes $[v]_F$ and $\mathbf{n}_F$.

**Step 2: ii) $\Rightarrow$ i).** If all jumps vanish, {eq}`eq:gluing-ibp` states that
$(\nabla_h v)_l \in L^2(\Omega)$ is the $l$-th weak partial derivative of $v$. Hence
$v \in H^1(\Omega)$ with $\nabla v = \nabla_h v$.

**Step 3: i) $\Rightarrow$ ii).** Let $v \in H^1(\Omega)$ with weak gradient $\nabla v$. For
$\phi \in C^{\infty}_c(\mathring{T})$, all facet integrals in {eq}`eq:gluing-ibp` vanish, so
$\int_T (\partial_l v - \partial_l v_T) \phi \,\mathrm{d}x = 0$ for all such $\phi$, and thus
$\nabla v = \nabla_h v$ almost everywhere, by {prf:ref}`lem:uniqueness-by-testing`.
Inserting this into {eq}`eq:gluing-ibp` and comparing with the definition of the weak
derivative gives

$$
\sum_{F \in \mathcal{F}_h^{\mathrm{int}}} \int_{F} [v]_F \, n_{F,l} \, \phi \,\mathrm{d}s = 0
\qquad \forall\, \phi \in C^{\infty}_c(\Omega), \; l = 1, \ldots, d.
$$

Now fix an interior facet $F = F_{i,j}$ and a point $x \in F \cap \Omega$ at which $F$ is
$C^1$ and which does not belong to any other element. Since there are only finitely many
elements and they are closed, a sufficiently small ball $B \subset \Omega$ around $x$ only
meets $T_i$ and $T_j$, so that $\Gamma_h \cap B = F \cap B$, and $F \cap B$ is a $C^1$
surface. Choosing $\phi$ supported in $B$, only the integral
over $F \cap B$ remains, and since the traces of such $\phi$ on $F \cap B$ can be chosen
freely, we conclude that the continuous function $[v]_F \, n_{F,l}$ vanishes on $F \cap B$
for every $l$. As $|\mathbf{n}_F| = 1$, this gives $[v]_F = 0$ on $F \cap B$. The excluded
points of $F$ form a set of vanishing $(d-1)$-dimensional measure, as the facets overlap
only in such sets, so $[v]_F = 0$ almost everywhere on $F$.

**Step 4: Continuity.** If $v$ is continuous on $\Omega$, then $v_{T_i} = v_{T_j}$ on
$F_{i,j} \cap \Omega$, which is $F_{i,j}$ up to a set of vanishing $(d-1)$-dimensional
measure, so ii) holds. Conversely, assume ii) and the connectivity property, and let
$x \in T \cap T' \cap \Omega$. If $T$ and $T'$ share a facet $F$ containing $x$ which is
the closure of the set where $F$ is $C^1$ (as for a full $(d-1)$-simplex), then $[v]_F$ is
continuous on $F$ and vanishes almost everywhere, hence everywhere on $F$, so
$v_T(x) = v_{T'}(x)$. Otherwise, by the connectivity property, we can walk around $x$ from
$T$ to $T'$ through a chain of elements containing $x$, in which any two consecutive
elements share a facet containing $x$. Along this chain, the values at $x$ coincide by
the first case, so again $v_T(x) = v_{T'}(x)$.
```

The connectivity property is intuitively clear for conforming simplicial meshes, as the
elements containing an interior point $x$ surround $x$ completely, and we take it for
granted here. The same property holds for the general meshes we draw, such as
[](#fig-general-mesh-facets), but not for every mesh one can construct. For the
applications below, we only need the implication from continuity to ii) and i), which
holds for every mesh.

### Conformity of the continuous Lagrange space

We can now combine {prf:ref}`thm:continuous-lagrange-space` and {prf:ref}`lem:gluing`.

```{prf:corollary} $H^1$-conformity of the Lagrange space
:label: cor:lagrange-h1-conforming

Let $\mathcal{T}_h$ be a conforming simplicial mesh of $\Omega$ and $k \geqslant 1$. Then

$$
\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h) \subset C^0(\overline{\Omega}) \cap H^1(\Omega),
$$

and for $v_h \in \mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)$, the weak gradient is the broken gradient,
$\nabla v_h = \nabla_h v_h$. In other words, $\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)$ is an
**$H^1$-conforming** finite element space. Moreover,

$$
\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)
= \{ v \in C^0(\overline{\Omega}) \;:\; v|_T \in \mathbb{P}_k(T) \;\; \forall\, T \in \mathcal{T}_h \}
= \mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h) \cap H^1(\Omega).
$$
```

```{prf:proof}
By {prf:ref}`thm:continuous-lagrange-space`, every $v_h \in \mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)$
is continuous on $\overline{\Omega}$. Since $v_h \in \mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h)
\subset C^1(\mathcal{T}_h)$, {prf:ref}`lem:gluing` gives $v_h \in H^1(\Omega)$ and
$\nabla v_h = \nabla_h v_h$. This proves the first inclusion in the chain

$$
\mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h)
\subset \mathbb{P}^{\mathrm{dc}}_k(\mathcal{T}_h) \cap H^1(\Omega)
\subset \{ v \in C^0(\overline{\Omega}) \;:\; v|_T \in \mathbb{P}_k(T) \;\; \forall\, T \}
\subset \mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h).
$$

The second inclusion follows from the converse part of {prf:ref}`lem:gluing`, which gives
continuity on $\Omega$, and the continuity of the polynomial pieces up to $\partial \Omega$.
The third holds since a continuous function satisfies the identifications in
{eq}`eq:continuous-lagrange-space`.
```

The chain of arguments is worth keeping in mind, as it is the same for every conforming
finite element space: identifying the degrees of freedom on shared faces makes the
pieces agree on these faces, which requires that the degrees of freedom on a face determine
the restriction of a shape function to that face; agreement on the facets makes the jumps
vanish; and vanishing jumps mean $H^1$-conformity, by the gluing lemma. The last identity
$\nabla v_h = \nabla_h v_h$ is what we use in practice: the bilinear form
$a(u_h, v_h) = \int_{\Omega} \nabla u_h \cdot \nabla v_h \,\mathrm{d}x$ can be computed element
by element, as a sum of integrals of polynomials.

```{prf:remark} Homogeneous Dirichlet boundary conditions
:label: rem:lagrange-dirichlet

For problems posed in $H^1_0(\Omega)$, we use the subspace
$\mathbb{P}^{\mathrm{c}}_{k,0}(\mathcal{T}_h) := \mathbb{P}^{\mathrm{c}}_k(\mathcal{T}_h) \cap H^1_0(\Omega)$.
By {prf:ref}`thm:trace-spaces`, $H^1_0(\Omega)$ is the kernel of the trace operator, and
as $v_h$ is continuous, its trace is simply its restriction to $\partial \Omega$. Every
global node on $\partial \Omega$ lies on an exterior facet, these facets cover
$\partial \Omega$, and by the argument in part i) of the proof of
{prf:ref}`thm:continuous-lagrange-space`, applied to each exterior facet, $v_h$ vanishes on $\partial \Omega$ if and only if $v_h(x) = 0$ for all
global nodes $x \in \partial \Omega$. Hence

$$
\mathbb{P}^{\mathrm{c}}_{k,0}(\mathcal{T}_h)
= \operatorname{span}\{ \varphi_x : x \in \mathcal{L}_k(\mathcal{T}_h) \setminus \partial \Omega \}.
$$
```
