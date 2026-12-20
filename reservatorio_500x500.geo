// Reservatorio fechado quadrado 500x500 ft^2 - Problema 6 (poco produtor interno QLINE)
lc = 31.25;
lc_well = 12.5;

Point(1) = {  0.0,   0.0, 0.0, lc};
Point(2) = {500.0,   0.0, 0.0, lc};
Point(3) = {500.0, 500.0, 0.0, lc};
Point(4) = {  0.0, 500.0, 0.0, lc};

// Pontos de monitoramento ao longo de y = 250 (poco produtor em (190, 250))
Point(5) = {240.0, 250.0, 0.0, lc}; // r = 50 ft
Point(6) = {315.0, 250.0, 0.0, lc}; // r = 125 ft
Point(7) = {440.0, 250.0, 0.0, lc}; // r = 250 ft
Point(8) = {190.0, 375.0, 0.0, lc}; // r = 125 ft (norte)

// Anel de refinamento ao redor do poco produtor (190, 250) evitando a singularidade exata
Point(9)  = {202.0, 250.0, 0.0, lc_well};
Point(10) = {178.0, 250.0, 0.0, lc_well};
Point(11) = {190.0, 262.0, 0.0, lc_well};
Point(12) = {190.0, 238.0, 0.0, lc_well};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Point{5, 6, 7, 8, 9, 10, 11, 12} In Surface{1};

Physical Curve("bottom") = {1};
Physical Curve("right")  = {2};
Physical Curve("top")    = {3};
Physical Curve("left")   = {4};
Physical Surface("domain") = {1};

Mesh.ElementOrder = 1;
