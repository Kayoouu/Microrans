// Tube circulaire droit, axe x (diamètre 1, longueur 2) : maillage de tube_gmsh_3d.toml.
// Mailler et écrire tube_gmsh_3d.msh :
//     gmsh -3 tube_gmsh_3d.geo -format msh41 -o tube_gmsh_3d.msh
// ou dans la fenêtre de Gmsh : ouvrir ce fichier, mailler en 3D, enregistrer le maillage.
SetFactory("OpenCASCADE");

R = 0.5;      // rayon
L = 2;        // longueur
h = 0.17;     // taille des mailles (diviser par 2 : 8 fois plus de cellules)

Cylinder(1) = {0, 0, 0,  L, 0, 0,  R};

// Groupes physiques : le nom devient celui de la frontière dans microrans.
// Numéros des surfaces : Tools > Options > Geometry > Surface labels.
Physical Surface("paroi")  = {1};
Physical Surface("sortie") = {2};
Physical Surface("entree") = {3};
Physical Volume("fluide")  = {1};      // sans lui, aucun tétraèdre dans le fichier

Mesh.MeshSizeMin = h;
Mesh.MeshSizeMax = h;
Mesh.ElementOrder = 1;                 // microrans lit l'ordre 1 seulement
