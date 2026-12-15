// Lower half of the channel (3 x 0.5), unstructured triangles, turned by 30 degrees about the origin so that
// no boundary is along x or y: tests the symmetry patch ("top", the channel's centreline) on an oblique plane.
lc = 0.05;   // cell size
Point(1) = {0, 0, 0, lc}; Point(2) = {3, 0, 0, lc}; Point(3) = {3, 0.5, 0, lc}; Point(4) = {0, 0.5, 0, lc};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Rotate {{0, 0, 1}, {0, 0, 0}, Pi/6} { Surface{1}; }
Physical Curve("bottom") = {1};   // wall
Physical Curve("right")  = {2};
Physical Curve("top")    = {3};   // centreline
Physical Curve("left")   = {4};
Physical Surface("fluid") = {1};
