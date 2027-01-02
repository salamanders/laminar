// Experimental outlet coupons, not replacement parts for the jet. Dimensions in mm.
// Bed is z=93 in the full-size jet. The downstream end of the sleeve marks z=104;
// the wall tops at z=98..102 leave 12..8 mm before the contraction at z=110.
// E.g. openscad --backend=Manifold --hardwarnings --export-format binstl -D 'design="dome"' -o dome.stl straw_exits.scad
design = "current"; // [current,short,dome,bowl,trim,wide,taper,combined]
assert(is_num(search([design], ["current", "short", "dome", "bowl", "trim", "wide", "taper", "combined"])[0]),
       str("Unknown straw layout: ", design));

bore_r = 24;
wide = design == "wide" || design == "combined";
opening = wide ? 3.08 : 3;
pitch = opening + 0.52;
trim_r = (wide || design == "trim") ? 23.96 : 23.48;
centre_r = wide ? 23.62 : 23.10;
relief = design == "dome" ? 2 : design == "bowl" ? -2 : 0;
top = (design == "short" || design == "combined") ? 5 : 7;
centres = [for (j = [-9:9], i = [-9:9])
           let(q = [pitch * (i + (abs(j) % 2) / 2), pitch * j * sqrt(3) / 2])
           if (norm(q) <= centre_r) q];
assert(len(centres) == 163, "Outer row changed");

module holes() {
    for (q = centres) translate(q) rotate(30) circle(r = opening / sqrt(3), $fn = 6);
}

// Trim a single shared wall surface, never independently cap adjacent cells.
module face() {
    if (relief == 0) cylinder(r = 24.4, h = top, $fn = 128);
    else rotate([0, 0, 1.40625]) rotate_extrude($fn = 128, convexity = 8)
        polygon(concat([[0, 0], [24.4, 0]],
            [for (k = [48:-1:0]) let(r = k*24.4/48)
                [r, top + relief * (1 - 2 * (r/bore_r)^2)]]));
}

difference() {
    cylinder(r = 26.8, h = 11, $fn = 128);
    translate([0, 0, -1]) cylinder(r = bore_r, h = 13, $fn = 128);
}

difference() {
    face();
    if (design != "taper") {
        translate([0, 0, -1]) linear_extrude(height = 13, convexity = 10)
            intersection() {
                circle(r = trim_r, $fn = 128);
                holes();
            }
    } else intersection() {
        translate([0, 0, -1]) cylinder(r = trim_r, h = 12, $fn = 128);
        union() for (q = centres)
            translate(q) rotate([0, 0, 30]) {
                // Grow the opening by 0.20 mm over the last 2 mm. Keep both
                // sections in a single cutter so edges don't graze each other.
                translate([0, 0, -1]) cylinder(r = opening/sqrt(3), h = top-1, $fn = 6);
                translate([0, 0, top-2])
                    cylinder(r1 = opening/sqrt(3), r2 = (opening+0.21)/sqrt(3), h = 2.1, $fn = 6);
            }
    }
}
