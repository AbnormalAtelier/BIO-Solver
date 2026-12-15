// Flat-plate boundary layer, CA3 Problem 2.3: plate 0 <= x <= Lx = 12 m, height Ly = 2 m, structured quads,
// plus a free-stream section of length Lin ahead of the plate (x < 0) whose floor is a symmetry plane.
// Without it the inlet sits on the leading edge and cannot respond to the plate: the free stream speeds up
// and the boundary layer comes out too thin (see tests/simple/README.md).
// Two blocks, so every cell stays a rectangle. Clustered towards the wall (y = 0) and the leading edge (x = 0).
Lx = 12; Ly = 2; Lin = 2;
Nx = 200;  rx = 1.015;    // cells along the plate, growth ratio (small cells at x = 0)
Nin = 80;  rin = 1.025;   // cells ahead of the plate, growth ratio (small cells at x = 0)
Ny = 120;   ry = 1.04;    // cells along y, growth ratio (small cells at y = 0)
Point(1) = {-Lin, 0, 0}; Point(2) = {0, 0, 0};  Point(3) = {Lx, 0, 0};
Point(4) = {Lx, Ly, 0};  Point(5) = {0, Ly, 0}; Point(6) = {-Lin, Ly, 0};
Line(1) = {2, 1};  Line(2) = {2, 3};  Line(3) = {3, 4};  Line(4) = {5, 4};   // each drawn away from x = 0 / y = 0
Line(5) = {5, 6};  Line(6) = {1, 6};  Line(7) = {2, 5};                      // 7: x = 0, between the blocks
Transfinite Curve {1, 5}    = Nin + 1 Using Progression rin;
Transfinite Curve {2, 4}    = Nx + 1 Using Progression rx;
Transfinite Curve {3, 6, 7} = Ny + 1 Using Progression ry;
Curve Loop(1) = {-1, 7, 5, -6};  Plane Surface(1) = {1};   // ahead of the plate
Curve Loop(2) = {2, 3, -4, -7};  Plane Surface(2) = {2};   // above the plate
Transfinite Surface {1, 2};
Recombine Surface {1, 2};
Physical Curve("upstream") = {1};    // y = 0, x < 0: symmetry
Physical Curve("bottom")   = {2};    // the plate
Physical Curve("right")    = {3};
Physical Curve("top")      = {4, 5};
Physical Curve("left")     = {6};
Physical Surface("fluid")  = {1, 2};
