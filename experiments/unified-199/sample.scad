// Cut an upright, layer-aligned sample straight from the Unified 199 export.
// openscad --backend=Manifold --hardwarnings --export-format binstl -o sample.stl sample.scad
mesh = "unified-199.stl";
centre = [-10, 5];
origin = [centre.x, centre.y, 43.2];
translate(-origin) {
    intersection() {
        import(mesh, convexity = 12);
        translate(origin) cylinder(r = 10.9, h = 27, $fn = 90);
    }
    translate(origin) difference() {
        cylinder(r = 11.4, h = 27.25, $fn = 96);
        translate([0, 0, -1]) rotate([0, 0, 0.9]) cylinder(r = 10.2, h = 29, $fn = 97);
    }
}
