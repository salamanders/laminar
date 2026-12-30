// Garden hose laminar jet | millimetres | OpenSCAD + BOSL2
// Low-head, open-discharge experiment. NOT a mains-pressure fitting.
// Two-piece screw-together shell (zero bolts) + 24 mm matched C2 S-curve expansion.
// Start with the dry fit_test. See README.md for hardware and water tests.
include <BOSL2/std.scad>
include <BOSL2/threading.scad>
include <BOSL2/isosurface.scad>

/* [View or print] */
// Single parts are bed-oriented. Views show water moving from -Z to +Z.
PART = "section"; // [section,assembly,exploded,fit_test,base,annular,gyroid,sleeve,nozzle]

/* [US 3/4-11.5 garden hose] */
// Extra DIAMETER, not radius. Adjust on fit_test, never by scaling the STL.
hose_clearance = 0.50; // [0:0.05:1]
// Face of coupling to washer seat. Check reach on short male ends.
seat_depth = 12.6; // [11:0.2:16]

/* [Screw-together main housing] */
// Extra DIAMETER on the coarse 45-deg housing threads (0.50 = 0.25 mm/side)
shell_clearance = 0.50; // [0.2:0.05:0.9]

/* [Conditioner] */
// Radial running clearance of removable inserts
insert_gap = 0.30; // [0.2:0.05:0.6]
// Length of the matched C2 S-curve expansion (24 mm = 38.0 deg max overhang)
expand_h = 24; // [20:2:40]
// Uncompressed open-cell aquarium foam bay (16 -> 15 mm seated; fits 7.5 mm gyroid + ~8 mm foam)
foam_thick = 16; // [10:1:30]
// Split the 15 mm foam bay into a 7.5 mm gyroid pre-mixer puck + ~8 mm foam pad
use_gyroid = true;
// Length of the cut cocktail straws, not including the retaining grid
cut_len = 28; // [22:1:55]
// Square opening; must be smaller than the OUTSIDE diameter of one straw (2.3/0.60 = 62.9% open)
grid_open = 2.3; // [1.2:0.1:3]

/* [Jet] */
exit_id = 8; // [6:0.5:14]
// Length of contraction, excluding settling space and straight outlet (42 mm = 41.8 deg max overhang)
nozzle_height = 42; // [38:1:75]
// Radial flat edge thickness at the 45-deg beveled outlet
lip = 0.25; // [0.2:0.05:1]

/* [Hidden] */
$fn = $preview ? 96 : 192;
$slop = 0;  // Explicit clearance variables only; do not stack BOSL2 slop.
eps = 0.05;
chamber_r = 25.8;
insert_r = chamber_r - insert_gap;
flow_r = 24;
wall = 2.8;

// Screw-together joint (nozzle = male, base = female, both print joint-down).
// Radial piston seal: standard 54 ID x 3 CS O-ring in 27.5..29.9 mm gland (20% squeeze).
// Coarse 45-deg flanks (thread_angle=90) and 45-deg stop/groove print support-free.
shell_pitch = 4.0;
shell_depth = 1.4;
shell_d = 64.0;          // male major diameter (r_major=32.0, r_minor=30.6)
shell_r_min = shell_d / 2 - shell_depth;
shell_od_r = 35.0;       // 70.0 mm fluted grip collar
seal_bore_r = 29.9;      // smooth female cylinder inside base
spigot_r = 29.65;        // 0.25 mm radial slip clearance on male nose
oring_root_r = 27.5;     // 55.0 mm groove floor (1.9% stretch on 54x3 O-ring)
oring_z0 = 1.2;          // flat groove bottom (inward step, zero overhang)
oring_z1 = 4.5;          // end of groove floor; 45-deg top flare ends at 6.65
oring_top_z = oring_z1 + (spigot_r - oring_root_r);
noz_th_z0 = 7.2;         // male thread start (2.3 full turns = 9.2 mm)
noz_th_z1 = 16.4;
stop_z0 = noz_th_z1 + 0.6; // 0.6 mm thread-runout relief before 45-deg stop cone
stop_mouth_r = 33.0;     // outer radius of base's 45-deg mating mouth bevel
// Exact axial overlap where nozzle's 45-deg stop cone seats on base's mouth bevel:
joint_overlap = stop_z0 + (stop_mouth_r - shell_r_min); // 19.4 mm

// Z increases from the joint mouth toward the hose in the base's PRINT frame.
grid_h = 1.2;
grid_web = 0.60;
grid_rim = 1.8;
gyroid_h = 7.5;
gyroid_cell = 8.8;
gyroid_iso = 0.36;
straw_len = cut_len + grid_h;
plate_h = 3;
pad_h = foam_thick - 1;
sleeve_z0 = joint_overlap;
plate_z = sleeve_z0 + straw_len + pad_h;
// 45-deg seating bevel transitions chamber_r (25.8) to flow_r (24), followed by
// the matched C2 S-curve expansion (ramp=0.20, max slope 1.25 -> 38.0 deg at 24 mm).
taper_z = plate_z + plate_h - insert_gap;
expand_z = taper_z + chamber_r - flow_r;
inlet_r = 9;
neck_z = expand_z + expand_h;
seat_z = neck_z + 6;
socket_r = 19;
hose_major = 25.4 * 1.0625 + hose_clearance;
hose_pitch = 25.4 / 11.5;
base_h = seat_z + seat_depth;

// Matched annular distributor geometry (local z=0 at foam face, hose at +Z).
guide_z0 = expand_z - plate_z;
guide_neck = neck_z - plate_z;
guide_land = guide_neck + 0.8;
guide_tip_r = 0.8;
guide_wall = 0.95;
guide_vane_cap = 1.1;
guide_hub_cap = 1.5;
guide_h = guide_land + guide_hub_cap;
guide_ri = [3.15, 6.10];
guide_exits = [8.55, 15.80];
guide_spoke = 1.0;
guide_spoke_h = guide_z0 + 0.74 * expand_h;
guide_spoke_cap = 1.2;
guide_steps = $preview ? 28 : 64;
guide_cap_steps = $preview ? 10 : 20;

settle_h = 8;
land_h = 0.4;
exit_r = exit_id / 2;
tip_z = settle_h + nozzle_height + land_h;
steps = $preview ? 48 : 128;

assert(insert_r - flow_r >= 1.2 && insert_gap > 0, "Check cartridge rim and gap");
assert(pad_h > 0 && straw_len > 0 && (!use_gyroid || pad_h - gyroid_h >= 4), "Invalid conditioner dimensions");
assert(exit_r > 0 && exit_r < flow_r && lip > 0 && lip < wall, "Check outlet");
assert(nozzle_height >= 1.875 * (flow_r - exit_r), "Contraction exceeds 45 degrees");
assert(expand_h >= 1.25 * (flow_r - inlet_r), "Expansion S-curve exceeds 45 degrees");
assert(oring_root_r - flow_r >= 3.2, "Wall under O-ring groove too thin");

// Smooth C2 cubic-ramped S-curve (ramp=0.20 at each end, constant middle slope 1.25).
// Zero slope and curvature at both ends, gentler overhang than a quintic.
function guide_f(t) = t > 0.5 ? 1 - guide_f(1 - t) :
    t >= 0.2 ? 1.25 * (t - 0.1) : let(u = 5 * t) 0.25 * u * u * u * (1 - u / 2);
function guide_df(t) = let(u = min(1, 5 * t, 5 * (1 - t))) 1.25 * u * u * (3 - 2 * u);
function guide_z(t) = guide_neck - expand_h * t;
function hull_r(z) = flow_r - (flow_r - inlet_r) * guide_f(min(1, max(0, (z - guide_z0) / expand_h)));

// Ergonomic grip flutes cut into the outer collars (zero overhangs, vertical).
module grip_flutes(r_outer, z0, z1, count = 16, r_cut = 2.8) {
    for (a = [0:360 / count:360 - 360 / count]) rotate([0, 0, a])
        translate([r_outer + r_cut - 0.95, 0, z0])
            cylinder(r = r_cut, h = z1 - z0, $fn = 32);
}

// Local z=0 is the flat washer seat; the hose enters from above.
module hose_cut() {
    translate([0, 0, 0.2])
        threaded_rod(d = hose_major, pitch = hose_pitch, l = seat_depth + 3,
                     internal = true, blunt_start = true, bevel = false, anchor = BOTTOM);
    cylinder(d = hose_major + 0.4, h = 2.6);
    translate([0, 0, seat_depth - 1.6])
        cylinder(d1 = hose_major - 2.8, d2 = hose_major + 0.5, h = 1.6 + eps);
    for (a = [0:30:330]) rotate([0, 0, a]) translate([socket_r + 1.4, 0, -2])
        cylinder(r = 2.5, h = seat_depth + 2 + eps, $fn = 36);
}

module fit_test() {
    // Same orientation, lead-in, washer shoulder and thread as the base.
    difference() {
        cylinder(r = socket_r, h = 3 + seat_depth);
        translate([0, 0, -eps]) cylinder(r = inlet_r, h = 3 + 2 * eps);
        translate([0, 0, 3]) hose_cut();
    }
}

module base_section() {
    body_r = chamber_r + wall;
    hull_steps = $preview ? 28 : 64;
    fem_d = shell_d + shell_clearance;
    fem_r = fem_d / 2;
    fem_r_min = fem_r - shell_depth;
    mouth_z = stop_mouth_r - fem_r_min;   // exact 45-deg mating mouth cone (2.15 mm)
    th_end_z = 12.0;                      // ~10.35 mm female thread (>2.5 turns)
    bore_z0 = th_end_z + (fem_r - seal_bore_r); // 45-deg lead into smooth seal bore (14.35)
    bore_z1 = joint_overlap;              // top of smooth seal bore (19.4)
    cham_z1 = bore_z1 + (seal_bore_r - chamber_r); // 45-deg transition to chamber_r (23.5)
    collar_top_z = 17.6;
    collar_taper_z = collar_top_z + (shell_od_r - body_r); // 45-deg outside step (24.0)

    outer_curve = [for (i = [0:hull_steps]) let(t = i / hull_steps)
        [body_r - (body_r - socket_r) * guide_f(t), expand_z + expand_h * t]];
    inner_curve = [for (i = [hull_steps:-1:0]) let(t = i / hull_steps)
        [flow_r - (flow_r - inlet_r) * guide_f(t), expand_z + expand_h * t]];

    difference() {
        rotate_extrude(convexity = 8) polygon(concat(
            [[stop_mouth_r, 0], [shell_od_r - 0.8, 0], [shell_od_r, 0.8],
             [shell_od_r, collar_top_z], [body_r, collar_taper_z]],
            outer_curve,
            [[socket_r, base_h - 0.8], [socket_r - 0.8, base_h], [inlet_r, base_h]],
            inner_curve,
            [[chamber_r, taper_z], [chamber_r, cham_z1],
             [seal_bore_r, bore_z1], [seal_bore_r, bore_z0],
             [fem_r_min, th_end_z], [fem_r_min, mouth_z]]
        ));
        // Coarse 45-deg female thread (blunt_start avoids cross-threading).
        translate([0, 0, mouth_z - 0.5])
            trapezoidal_threaded_rod(
                d = fem_d, l = th_end_z - mouth_z + 0.5, pitch = shell_pitch,
                thread_angle = 90, thread_depth = shell_depth,
                internal = true, blunt_start = true, bevel = false, anchor = BOTTOM);
        // Clean 45-deg lead-in cone at the top of the female thread (eliminates groove roof overhang).
        translate([0, 0, th_end_z - 0.2])
            cylinder(r1 = fem_r, r2 = seal_bore_r, h = bore_z0 - (th_end_z - 0.2) + eps);
        grip_flutes(shell_od_r, 2.0, collar_top_z - 1.5);
        translate([0, 0, seat_z]) hose_cut();
    }
}

// Increase radial width on the slopes to maintain normal wall thickness.
function guide_side(ri, ro, side) = concat(
    [[ri + side * guide_wall / 2, guide_land]],
    [for (i = [0:guide_steps]) let(
        t = i / guide_steps, f = guide_f(t), slope = (ro - ri) * guide_df(t) / expand_h,
        width = (guide_wall + (1.1 - guide_wall) * f) * sqrt(1 + slope * slope))
        [ri + (ro - ri) * f + side * width / 2, guide_z(t)]],
    [[ro + side * 1.1 / 2, 0]]);

module annular_distributor() {
    // Print wide ribbed face down, narrow rounded noses up. Inlet vane radii
    // [3.15, 6.10] mm are shifted slightly inward for center-faster turbulent
    // hose flow, eliminating recirculation across all three curved passages.
    hub_r = 2.9;
    assert(guide_ri[0] - guide_wall / 2 - guide_tip_r >= 1.8 && guide_h < seat_z - plate_z,
           "Check guide inlet clearance");
    union() {
        // Centrebody with a 2:1 elliptical nosecone facing the inlet.
        rotate_extrude(convexity = 4) polygon(concat(
            [[0, 0], [0, guide_h]],
            [for (k = [1:guide_cap_steps]) let(th = 90 * (1 - k / guide_cap_steps))
                [guide_tip_r * cos(th), guide_land + guide_hub_cap * sin(th)]],
            [for (i = [0:guide_steps]) let(t = i / guide_steps)
                [guide_tip_r + (hub_r - guide_tip_r) * guide_f(t), guide_z(t)]],
            [[hub_r, 0]]));
        // Two curved annular vanes with rounded elliptical leading edges.
        for (j = [0:1]) {
            ri = guide_ri[j];
            rotate_extrude(convexity = 6) polygon(concat(
                guide_side(ri, guide_exits[j], 1),
                reverse(guide_side(ri, guide_exits[j], -1)),
                [for (k = [1:guide_cap_steps - 1]) let(th = 180 * (1 - k / guide_cap_steps))
                    [ri + guide_wall / 2 * cos(th), guide_land + guide_vane_cap * sin(th)]]));
        }
        // Flush outer ring tucked completely behind flow_r=24 mm on the 45-deg
        // seating bevel (0.04 mm relief) for a zero-step outer water wall.
        seat_relief = 0.04;
        rim_c = insert_r + plate_h - seat_relief;
        rim_lip = 0.25;
        rim_cx = flow_r + rim_lip;
        rim_cz = rim_c - rim_cx - rim_lip * sqrt(2);
        assert(rim_cz > plate_h - seat_relief + 0.3, "Check outer rim height");
        rotate_extrude(convexity = 4) polygon(concat(
            [[flow_r, 0], [insert_r, 0], [insert_r, plate_h - seat_relief]],
            [for (k = [0:guide_cap_steps]) let(th = 45 + 135 * k / guide_cap_steps)
                [rim_cx + rim_lip * cos(th), rim_cz + rim_lip * sin(th)]]));
        // Four 3/4-height streamlined spokes follow the S-curve hull (0.22 mm
        // radial clearance) with elliptical upstream noses and tangent corners.
        spoke_clear = 0.22;
        spoke_base_r = flow_r + 0.4;
        spoke_cr = 2.5;
        spoke_m = (flow_r - inlet_r) * 1.25 / expand_h;
        spoke_ang = atan(spoke_m);
        spoke_r_top = hull_r(guide_spoke_h) - spoke_clear;
        spoke_cx = spoke_r_top + spoke_cr * (sin(spoke_ang) - 1) / cos(spoke_ang);
        spoke_cz = guide_spoke_h - spoke_cr;
        spoke_zt = spoke_cz + spoke_cr * sin(spoke_ang);
        assert(spoke_cx > 8.5 && spoke_zt > guide_z0 + 0.20 * expand_h, "Check tall spoke corner");
        intersection() {
            rotate_extrude(convexity = 6) polygon(concat(
                [[0, 0], [spoke_base_r, 0], [spoke_base_r, rim_cz - 0.2]],
                [for (i = [0:guide_steps]) let(z = guide_z0 + (spoke_zt - guide_z0) * i / guide_steps)
                    [min(spoke_base_r, hull_r(z) - spoke_clear), z]],
                [for (k = [1:guide_cap_steps]) let(th = spoke_ang + (90 - spoke_ang) * k / guide_cap_steps)
                    [spoke_cx + spoke_cr * cos(th), spoke_cz + spoke_cr * sin(th)]],
                [[0, guide_spoke_h]]));
            union() for (a = [0, 90]) rotate([0, 0, a])
                rotate([90, 0, 90]) linear_extrude(height = 2 * insert_r, center = true) polygon(concat(
                    [[-guide_spoke / 2, 0], [guide_spoke / 2, 0]],
                    [for (k = [0:guide_cap_steps]) let(th = 180 * k / guide_cap_steps)
                        [guide_spoke / 2 * cos(th), guide_spoke_h - guide_spoke_cap + guide_spoke_cap * sin(th)]]));
        }
    }
}

// Optional 7.5 mm Sheet-Gyroid pre-mixer puck (~76% open porosity, ~0.95 mm walls).
// Seats immediately downstream of annular.stl ahead of an ~8 mm sponge in the standard base.
function _gyroid_puck_field(x, y, z) =
    let(
        r = sqrt(x * x + y * y),
        k = 360 / gyroid_cell,
        g = abs(sin(k * x) * cos(k * y) + sin(k * y) * cos(k * z) + sin(k * z) * cos(k * x)) - gyroid_iso
    )
    max(min(g, flow_r - r), r - insert_r);

module gyroid_puck() {
    vox = $preview ? 1.3 : 0.72;
    bb = [[-insert_r - 1, -insert_r - 1, 0], [insert_r + 1, insert_r + 1, gyroid_h]];
    isosurface(
        function(x, y, z) _gyroid_puck_field(x, y, z),
        [-INF, 0], bounding_box = bb, voxel_size = vox, exact_bounds = true, convexity = 12);
}

// Print grid on the bed, then flip for use: grid faces the nozzle.
// Solid 1.8 mm outer grid border blocks peripheral straw-packing bypass;
// 2.3 mm openings / 0.60 mm ribs raise open area to 62.9% to halve wake wobble.
module straw_sleeve() {
    pitch = grid_open + grid_web;
    n = ceil(flow_r / pitch);
    union() {
        rotate_extrude() translate([flow_r, 0]) square([insert_r - flow_r, straw_len]);
        linear_extrude(height = grid_h, convexity = 8) intersection() {
            circle(r = flow_r + 0.5);
            union() {
                difference() {
                    circle(r = flow_r + 0.6);
                    circle(r = flow_r - grid_rim);
                }
                for (a = [0, 90], i = [-n:n]) rotate(a) translate([(i + 0.5) * pitch, 0])
                    square([grid_web, 2 * insert_r], center = true);
            }
        }
    }
}

// Quintic smoothstep contraction: zero slope and curvature at both ends.
function smooth5(t) = t * t * t * (10 + t * (-15 + 6 * t));
function contour(t, offset = 0) = [
    flow_r - (flow_r - exit_r) * smooth5(t) + offset,
    settle_h + nozzle_height * t
];

module nozzle_cone() {
    bevel_h = wall - lip; // 45-deg external bevel to crisp 0.25 mm exit rim
    // Recess the inner thread core 0.15 mm inside shell_r_min so the union with
    // trapezoidal_threaded_rod has zero coincident faces (zero degenerate facets).
    th_core_r = shell_r_min - 0.15;
    // Drop straight onto the slim 2.8 mm quintic wall right behind a 1.1 mm
    // stop rim (z=19.4..20.5 at r=33.0), eliminating the bulky external collar.
    collar_z1 = joint_overlap + 1.1; // 20.5
    shoulder_h = 2.0;
    outer_pts = [for (i = [0:steps]) let(
        t = i / steps, z = settle_h + nozzle_height * t,
        r_nom = contour(t, min(wall, lip + (wall - lip) * (tip_z - z) / bevel_h))[0],
        s_sh = min(1, max(0, (z - collar_z1) / shoulder_h)),
        b_sh = smooth5(s_sh),
        r_col = z < collar_z1 ? stop_mouth_r : (1 - b_sh) * stop_mouth_r + b_sh * r_nom)
        if (z > collar_z1) [r_col, z]];

    // Six thin 2.2 mm pill-rounded axial grip fins (placed at 30..330 deg so Y=0
    // cutaway views slice cleanly between fins). Rests 100% inside stop_mouth_r (0 overhangs).
    fin_w = 2.2;
    fin_r = stop_mouth_r - 0.25; // 32.75 mm (65.5 mm grip span, recessed 0.25 mm for clean CSG)
    fin_z0 = joint_overlap + 0.55;
    fin_z_elbow = 23.8;
    fin_z1 = 33.6;
    fin_steps = $preview ? 24 : 48;

    union() {
        rotate_extrude(convexity = 8) polygon(concat(
            [[flow_r, 0], [spigot_r - 0.5, 0], [spigot_r, 0.5],
             [spigot_r, oring_z0], [oring_root_r, oring_z0],
             [oring_root_r, oring_z1], [spigot_r, oring_top_z],
             [spigot_r, (noz_th_z0 - 0.15) - (th_core_r - spigot_r)],
             [th_core_r, noz_th_z0 - 0.15], [th_core_r, noz_th_z1 + 0.15],
             [shell_r_min, noz_th_z1 + 0.30], [shell_r_min, stop_z0],
             [stop_mouth_r, joint_overlap], [stop_mouth_r, collar_z1]],
            outer_pts,
            [[exit_r + lip, tip_z], [exit_r, tip_z]],
            [for (i = [steps:-1:0]) contour(i / steps)]
        ));
        // Coarse 45-deg male thread fused onto the solid thread barrel.
        translate([0, 0, noz_th_z0])
            difference() {
                trapezoidal_threaded_rod(
                    d = shell_d, l = noz_th_z1 - noz_th_z0, pitch = shell_pitch,
                    thread_angle = 90, thread_depth = shell_depth,
                    internal = false, blunt_start = true, bevel = false, anchor = BOTTOM);
                translate([0, 0, -eps])
                    cylinder(r = shell_r_min - 1.0, h = noz_th_z1 - noz_th_z0 + 2 * eps);
            }
        // Six low-mass finger-grip fins connecting the stop rim to the quintic shell.
        intersection() {
            rotate_extrude(convexity = 6) polygon(concat(
                [for (i = [0:fin_steps]) let(
                    u = i / fin_steps, z = fin_z0 + (fin_z1 - fin_z0) * u,
                    s = max(0, (z - fin_z_elbow) / (fin_z1 - fin_z_elbow)),
                    ro = (fin_r + 1.05) - 21.7 * (0.25 * s * s + 0.75 * s))
                    [ro, z]],
                [for (i = [fin_steps:-1:0]) let(
                    u = i / fin_steps, z = fin_z0 + (fin_z1 - fin_z0) * u,
                    ri = contour((z - settle_h) / nozzle_height, 1.2)[0])
                    [ri, z]]
            ));
            translate([0, 0, fin_z0 - 0.5])
                linear_extrude(height = fin_z1 - fin_z0 + 1.0, convexity = 8)
                    for (a = [30, 90, 150]) rotate(a)
                        hull() for (sx = [-1, 1])
                            translate([sx * (fin_r - fin_w / 2), 0])
                                circle(d = fin_w, $fn = 24);
        }
    }
}

// Purchased items are reference envelopes, not printable parts.
module example_straws() {
    linear_extrude(height = cut_len, convexity = 16) union()
        for (j = [-9:9], i = [-8:8])
            let(p = 4 * [i + (abs(j) % 2) / 2, j * sqrt(3) / 2])
            if (norm(p) <= flow_r - 2) translate(p) difference() {
                circle(d = 3.96, $fn = 24);
                circle(d = 3.36, $fn = 24);
            }
}
module washer() {
    rotate_extrude() translate([8, 0]) square([4.5, 3]);
}
module seal(explode) {
    // 54 mm ID x 3 mm CS radial O-ring (compressed to 2.4 mm radially when assembled).
    rotate_extrude() translate([oring_root_r + (explode ? 1.5 : 1.2), 0])
        scale(explode ? [1, 1] : [0.8, 1.25]) circle(d = 3, $fn = 48);
}

module layout(explode = false) {
    gap = explode ? 12 : 0;
    g_step = (explode && use_gyroid) ? gap : 0;
    // Nozzle nose sits at z=0 in assembly coordinates; base overlaps down to z=-joint_overlap.
    // Rotate base by 67.5 deg to match the exact centered meshing phase (aligns grip flutes too).
    color("SteelBlue") translate([0, 0, joint_overlap]) rotate([180, 0, 67.5]) base_section();
    color("DimGray") translate([0, 0, joint_overlap - seat_z - 3 - 3 * gap]) washer();
    shift = explode ? (plate_z - sleeve_z0) + guide_h + gap : 0;
    color("DarkOrange") translate([0, 0, shift - (plate_z - sleeve_z0)]) rotate([180, 0, 45]) annular_distributor();
    if (use_gyroid) {
        color("MediumSeaGreen") translate([0, 0, shift + gap - (plate_z - sleeve_z0)]) gyroid_puck();
        color("CadetBlue") translate([0, 0, shift + gap + g_step + gyroid_h - (plate_z - sleeve_z0)])
            cylinder(r = chamber_r, h = pad_h - gyroid_h);
    } else {
        color("CadetBlue") translate([0, 0, shift + gap - (plate_z - sleeve_z0)]) cylinder(r = chamber_r, h = pad_h);
    }
    color("Gold") translate([0, 0, shift + 2 * gap + g_step]) rotate([180, 0, 0]) straw_sleeve();
    color("Ivory") translate([0, 0, shift + 2 * gap + g_step - straw_len]) example_straws();
    color("DimGray") translate([0, 0, shift + 3 * gap + g_step + (oring_z0 + oring_z1) / 2]) seal(explode);
    color("LightSkyBlue") translate([0, 0, shift + 4 * gap + g_step]) nozzle_cone();
}

if      (PART == "base")     base_section();
else if (PART == "fit_test") fit_test();
else if (PART == "annular")  annular_distributor();
else if (PART == "gyroid")   gyroid_puck();
else if (PART == "sleeve")   straw_sleeve();
else if (PART == "nozzle")   nozzle_cone();
else if (PART == "assembly") layout();
else if (PART == "exploded") layout(true);
else if (PART == "section")  difference() {
    layout();
    translate([-50, -50, -(base_h - joint_overlap) - 1]) cube([100, 50, base_h - joint_overlap + tip_z + 2]);
}
else assert(false, str("Unknown PART: ", PART));
