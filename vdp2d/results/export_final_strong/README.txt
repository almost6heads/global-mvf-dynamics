Van der Pol discretization of Section 2.2 (vdp2d_simulations.jl, task final_strong)
Vector field: x' = y, y' = mu (1 - x^2) y - x with mu = 1.0.
X = inside of the periodic orbit of f_alpha = R_alpha f with alpha = 0.2 through the ray
{y = 0, x > 0}. The vector field f crosses the boundary inward, i.e., every boundary point is a
strong entrance point.
vertices.txt           : nv x 2 coordinates
triangles.txt          : nt x 3 vertex indices (1-based, counterclockwise)
boundary_loop.txt      : boundary vertices of X, counterclockwise (1-based)
firewall*.txt          : vertices of the firewalls (closed polygons, unions of mesh edges)
dam*.txt               : vertices of the dams (open polylines, unions of mesh edges)
triangle_morse_set.txt : Morse set of every triangle (0 = none) for
                         the finest strongly accumulating multivector field (create_strong_mvf)
Conley indices of the Morse sets over GF(2):
  Morse set 1: 1,1,0
  Morse set 2: 0,0,1
