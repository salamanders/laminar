// Garden hose laminar jet | millimetres | OpenSCAD + BOSL2
// Low-head, open-discharge experiment. NOT a mains-pressure fitting.
// Two-piece screw-together shell (zero bolts) + 24 mm matched C2 S-curve expansion.
// Start with the dry fit_test. See README.md for hardware and water tests.
include <BOSL2/std.scad>
include <BOSL2/threading.scad>
include <BOSL2/isosurface.scad>

/* [View or print] */
// Single parts are bed-oriented. Views show water moving from -Z to +Z.
PART = "section"; // [section,assembly,exploded,fit_test,base,annular,gyroid,sleeve,nozzle,unified,unified_section,inlet_test,overhang_test]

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

/* [Unified 1-piece print-in-place] */
// Extruder nozzle target for PART="unified" (0.4 mm recommended balance of stream quality & print time)
unified_fdm_nozzle = 0.4; // [0.2:0.1:0.4]

/* [Hidden] */
$fn = $preview ? 96 : 192;
$slop = 0;  // Explicit clearance variables only; do not stack BOSL2 slop.
eps = 0.05;
chamber_r = 25.8;
insert_r = chamber_r - insert_gap;
flow_r = 24;
wall = 2.8;

// Baby-bottle screw joint (base = male-threaded straw jar, nozzle = female screw cap + cone;
// both print joint-down with zero supports).
// Radial piston seal: standard 56 ID x 3 CS O-ring in 28.4..30.8 mm gland (20% squeeze).
// Coarse 45-deg flanks (thread_angle=90) and 45-deg stop/groove print support-free.
body_r = chamber_r + wall; // 28.6 mm (57.2 mm outer straw-jar barrel)
shell_pitch = 4.0;
shell_depth = 1.4;
shell_r_min = body_r;                       // male thread root sits directly on jar barrel
shell_d = 2 * (shell_r_min + shell_depth);  // 60.0 mm male major diameter (r_major=30.0)
shell_od_r = 33.5;       // 67.0 mm fluted screw-ring OD on nozzle cap
oring_root_r = 28.4;     // 56.8 mm groove floor on jar (1.4% stretch on 56x3 O-ring)
seal_bore_r = 30.8;      // smooth female seal cylinder inside nozzle cap mouth
spigot_r = 30.55;        // 0.25 mm radial slip clearance on jar seal lands
base_th_z0 = 1.8;        // male thread near jar mouth (2.3 full turns = 9.2 mm)
base_th_z1 = 11.0;
oring_z0 = 14.0;         // O-ring groove floor behind threads (inward top step -> 0 overhang)
oring_z1 = 17.3;         // 45-deg upper groove wall flares to spigot_r at 19.45
oring_top_z = oring_z1 + (spigot_r - oring_root_r);
stop_z0 = oring_top_z + 0.7; // 0.7 mm upper gland land before 45-deg stop cone (20.15)
stop_mouth_r = 32.0;     // outer radius of 45-deg positive stop cone (stop_z1 = 21.60)
stop_z1 = stop_z0 + (stop_mouth_r - spigot_r);
noz_mouth_r = stop_mouth_r - 0.2; // 31.8 mm (leaves 0.2 mm face gap when cones seat)
// Exact axial overlap (z_noz + z_base) where nozzle's 45-deg mouth seats on jar's stop cone:
joint_overlap = noz_mouth_r + stop_z0 - spigot_r; // 21.4 mm

// Z increases from the jar mouth toward the hose in base.stl's PRINT frame.
// sleeve.stl protrudes 4.5 mm above the jar mouth like a baby-bottle nipple insert,
// filling nozzle.stl's 45-deg internal cap transition flush to the 48 mm water bore.
grid_h = 1.2;
grid_web = 0.60;
grid_rim = 1.8;
gyroid_h = 7.5;
gyroid_cell = 8.8;
gyroid_iso = 0.36;
straw_len = cut_len + grid_h;
sleeve_protrude = 4.5;
sleeve_bevel = 1.35;
plate_h = 3;
pad_h = foam_thick - 1;
plate_z = (straw_len - sleeve_protrude) + pad_h; // 39.7 mm inside jar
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
base_h = seat_z + seat_depth; // 86.8 mm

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
sleeve_grid_z = joint_overlap + sleeve_protrude; // 25.9 mm in nozzle frame
nozzle_z0 = sleeve_grid_z + settle_h;            // 33.9 mm start of quintic contraction
tip_z = nozzle_z0 + nozzle_height + land_h;      // 76.3 mm nozzle height
steps = $preview ? 48 : 128;

assert(insert_r - flow_r >= 1.2 && insert_gap > 0, "Check cartridge rim and gap");
assert(pad_h > 0 && straw_len > sleeve_protrude && (!use_gyroid || pad_h - gyroid_h >= 4), "Invalid conditioner dimensions");
assert(exit_r > 0 && exit_r < flow_r && lip > 0 && lip < wall, "Check outlet");
assert(nozzle_height >= 1.875 * (flow_r - exit_r), "Contraction exceeds 45 degrees");
assert(expand_h >= 1.25 * (flow_r - inlet_r), "Expansion S-curve exceeds 45 degrees");
assert(oring_root_r - chamber_r >= 2.4, "Wall under O-ring groove too thin");

// Smooth C2 cubic-ramped S-curve (ramp=0.20 at each end, constant middle slope 1.25).
// Zero slope and curvature at both ends, gentler overhang than a quintic.
function guide_f(t) = t > 0.5 ? 1 - guide_f(1 - t) :
    t >= 0.2 ? 1.25 * (t - 0.1) : let(u = 5 * t) 0.25 * u * u * u * (1 - u / 2);
function guide_df(t) = let(u = min(1, 5 * t, 5 * (1 - t))) 1.25 * u * u * (3 - 2 * u);
function guide_z(t) = guide_neck - expand_h * t;
function hull_r(z) = flow_r - (flow_r - inlet_r) * guide_f(min(1, max(0, (z - guide_z0) / expand_h)));

// Ergonomic grip flutes cut into the outer screw ring (zero overhangs, vertical).
module grip_flutes(r_outer, z0, z1, count = 16, r_cut = 2.6, depth = 0.80) {
    for (a = [0:360 / count:360 - 360 / count]) rotate([0, 0, a])
        translate([r_outer + r_cut - depth, 0, z0])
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
    hull_steps = $preview ? 28 : 64;
    // Recess thread core 0.15 mm inside shell_r_min so union has zero coincident faces.
    th_core_r = shell_r_min - 0.15;
    ramp_z1 = base_th_z1 + 0.15 + (spigot_r - th_core_r); // 13.25 (45-deg ramp to seal land)
    stop_top_z = stop_z1 + 0.6;                           // 22.20
    stop_back_z = stop_top_z + (stop_mouth_r - body_r);   // 25.60 (back to 57.2 mm jar wall)
    assert(taper_z > stop_back_z + 2, "Jar barrel too short for external thread/seal");

    outer_curve = [for (i = [0:hull_steps]) let(t = i / hull_steps)
        [body_r - (body_r - socket_r) * guide_f(t), expand_z + expand_h * t]];
    inner_curve = [for (i = [hull_steps:-1:0]) let(t = i / hull_steps)
        [flow_r - (flow_r - inlet_r) * guide_f(t), expand_z + expand_h * t]];

    difference() {
        union() {
            rotate_extrude(convexity = 8) polygon(concat(
                [[chamber_r, 0], [body_r - 0.4, 0], [body_r, 0.4],
                 [body_r, base_th_z0 - 0.30], [th_core_r, base_th_z0 - 0.15],
                 [th_core_r, base_th_z1 + 0.15], [spigot_r, ramp_z1],
                 [spigot_r, oring_z0], [oring_root_r, oring_z0],
                 [oring_root_r, oring_z1], [spigot_r, oring_top_z],
                 [spigot_r, stop_z0], [stop_mouth_r, stop_z1],
                 [stop_mouth_r, stop_top_z], [body_r, stop_back_z]],
                outer_curve,
                [[socket_r, base_h - 0.8], [socket_r - 0.8, base_h], [inlet_r, base_h]],
                inner_curve,
                [[chamber_r, taper_z]]
            ));
            // Coarse 45-deg male threads directly on the outside of the straw jar barrel.
            translate([0, 0, base_th_z0])
                difference() {
                    trapezoidal_threaded_rod(
                        d = shell_d, l = base_th_z1 - base_th_z0, pitch = shell_pitch,
                        thread_angle = 90, thread_depth = shell_depth,
                        internal = false, blunt_start = true, bevel = false, anchor = BOTTOM);
                    translate([0, 0, -eps])
                        cylinder(r = shell_r_min - 1.0, h = base_th_z1 - base_th_z0 + 2 * eps);
                }
        }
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
// 45-deg outer grid bevel tucks flush into nozzle.stl's 45-deg internal cap transition;
// solid 1.8 mm outer grid border blocks peripheral straw-packing bypass.
module straw_sleeve() {
    pitch = grid_open + grid_web;
    n = ceil(flow_r / pitch);
    r_grid_tip = insert_r - sleeve_bevel; // 24.15 mm at z=0
    union() {
        rotate_extrude() polygon([
            [flow_r, 0], [r_grid_tip, 0], [insert_r, sleeve_bevel],
            [insert_r, straw_len], [flow_r, straw_len]
        ]);
        linear_extrude(height = grid_h, convexity = 8) intersection() {
            circle(r = r_grid_tip - 0.03);
            union() {
                difference() {
                    circle(r = r_grid_tip);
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
    nozzle_z0 + nozzle_height * t
];

module nozzle_cone() {
    // Baby-bottle screw cap + smooth 2.8 mm-wall quintic nipple (prints skirt-down, 0 supports).
    bevel_h = wall - lip; // 45-deg external bevel to crisp 0.25 mm exit rim
    fem_d = shell_d + shell_clearance;
    fem_r = fem_d / 2;                   // 30.25
    fem_r_min = fem_r - shell_depth;     // 28.85
    bore_z0 = noz_mouth_r - seal_bore_r; // 1.00 (45-deg stop bevel at mouth)
    bore_z1 = 8.40;                      // top of smooth O-ring seal bore
    th_z0 = bore_z1 + (seal_bore_r - fem_r_min); // 10.35 (45-deg lead into female thread)
    th_z1 = 21.40;                       // top of female thread core
    ceil_z1 = th_z1 + (fem_r_min - flow_r);      // 26.25 (45-deg internal ceiling to flow_r)
    cap_top_z = 20.60;                   // top of 67.0 mm fluted screw ring
    cap_taper_z = cap_top_z + (shell_od_r - (flow_r + wall)); // 27.30 (45-deg step to 2.8 mm wall)
    assert(cap_taper_z < nozzle_z0 - 1, "Screw ring encroaches on quintic curve");

    outer_pts = [for (i = [0:steps]) let(
        t = i / steps, z = nozzle_z0 + nozzle_height * t,
        r_nom = contour(t, min(wall, lip + (wall - lip) * (tip_z - z) / bevel_h))[0])
        [r_nom, z]];

    difference() {
        rotate_extrude(convexity = 8) polygon(concat(
            [[noz_mouth_r, 0], [shell_od_r - 0.8, 0], [shell_od_r, 0.8],
             [shell_od_r, cap_top_z], [flow_r + wall, cap_taper_z]],
            outer_pts,
            [[exit_r + lip, tip_z], [exit_r, tip_z]],
            [for (i = [steps:-1:0]) contour(i / steps)],
            [[flow_r, ceil_z1], [fem_r_min, th_z1], [fem_r_min, th_z0],
             [seal_bore_r, bore_z1], [seal_bore_r, bore_z0]]
        ));
        // Coarse 45-deg female thread wrapping backward over the straw jar; top end
        // tapers out cleanly at 45 deg just ahead of th_z1 (zero roof overhang, zero step).
        intersection() {
            translate([0, 0, bore_z1 + (seal_bore_r - fem_r) - 0.2])
                trapezoidal_threaded_rod(
                    d = fem_d, l = th_z1 - (bore_z1 + (seal_bore_r - fem_r) - 0.2), pitch = shell_pitch,
                    thread_angle = 90, thread_depth = shell_depth,
                    internal = true, blunt_start = true, bevel = false, anchor = BOTTOM);
            cylinder(r1 = th_z1 + fem_r_min - 0.10, r2 = 0, h = th_z1 + fem_r_min - 0.10);
        }
        grip_flutes(shell_od_r, 1.8, cap_top_z - 1.4);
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
    // 56 mm ID x 3 mm CS radial O-ring (compressed to 2.4 mm radially when assembled).
    rotate_extrude() translate([oring_root_r + (explode ? 1.5 : 1.2), 0])
        scale(explode ? [1, 1] : [0.8, 1.25]) circle(d = 3, $fn = 48);
}

module layout(explode = false) {
    gap = explode ? 12 : 0;
    g_step = (explode && use_gyroid) ? gap : 0;
    plate_world_z = joint_overlap - plate_z; // -18.3 mm
    // Nozzle screw-cap mouth sits at z=0; straw jar telescopes up to z=+joint_overlap (21.4 mm).
    color("SteelBlue") translate([0, 0, joint_overlap]) rotate([180, 0, 90]) base_section();
    color("DimGray") translate([0, 0, joint_overlap - seat_z - 3 - 3 * gap]) washer();
    shift = explode ? plate_z + guide_h + gap : 0;
    color("DarkOrange") translate([0, 0, shift + plate_world_z]) rotate([180, 0, 45]) annular_distributor();
    if (use_gyroid) {
        color("MediumSeaGreen") translate([0, 0, shift + gap + plate_world_z]) gyroid_puck();
        color("CadetBlue") translate([0, 0, shift + gap + g_step + gyroid_h + plate_world_z])
            cylinder(r = chamber_r, h = pad_h - gyroid_h);
    } else {
        color("CadetBlue") translate([0, 0, shift + gap + plate_world_z]) cylinder(r = chamber_r, h = pad_h);
    }
    color("Gold") translate([0, 0, shift + 2 * gap + g_step + sleeve_grid_z]) rotate([180, 0, 0]) straw_sleeve();
    color("Ivory") translate([0, 0, shift + 2 * gap + g_step + sleeve_grid_z - straw_len]) example_straws();
    color("DimGray") translate([0, 0, shift + 3 * gap + g_step + joint_overlap - (oring_z0 + oring_z1) / 2]) seal(explode);
    color("LightSkyBlue") translate([0, 0, shift + 4 * gap + g_step]) nozzle_cone();
}

// ============================================================================
// 1-Piece Print-in-Place Unified Laminar Jet (PART = "unified")
// Prints upright (female hose end on build plate z=0, 8 mm exit tip at top)
// designed for no removable supports; use a hose washer:
//   - 47 mm bed-anchor foot + female US 3/4-11.5 NH hose socket + 45-deg cone seat
//   - Fused 3-passage C2 S-curve annular distributor with 45-deg cathedral-arch leading edges
//   - Graded Sheet-Gyroid with local roots below and stepped honeycomb arches above
//   - Gridless shared-wall hexagonal honeycomb ("printed straws", continuous Arachne toolpath)
//   - Settling chamber + 42 mm quintic 36:1 contraction to 45-deg beveled 8 mm exit lip
// ============================================================================
u_hex_w    = unified_fdm_nozzle <= 0.23 ? 0.26 : (unified_fdm_nozzle <= 0.33 ? 0.36 : 0.52);
u_hex_d    = unified_fdm_nozzle <= 0.23 ? 2.20 : (unified_fdm_nozzle <= 0.33 ? 2.60 : 3.00);
// Control clipping independently of pitch: a small pitch increase can otherwise drop
// a whole row of channels. Defaults stay flat and match the production hex pattern.
u_hex_trim_r = flow_r - u_hex_w;
u_hex_limit_r = flow_r - 0.30 * u_hex_d;
u_gyr_c0   = unified_fdm_nozzle <= 0.23 ? 7.6  : (unified_fdm_nozzle <= 0.33 ? 8.0  : 8.5);
u_gyr_c1   = unified_fdm_nozzle <= 0.23 ? 3.8  : (unified_fdm_nozzle <= 0.33 ? 4.3  : 4.8);
u_gyr_h    = unified_fdm_nozzle <= 0.23 ? 16.0 : (unified_fdm_nozzle <= 0.33 ? 18.0 : 20.0);
u_hex_h    = unified_fdm_nozzle <= 0.23 ? 28.0 : (unified_fdm_nozzle <= 0.33 ? 31.0 : 35.0);
u_post_r   = 0.45; // honeycomb support post radius (nominal post size before clearance)
u_settle_h = unified_fdm_nozzle <= 0.23 ? 8.5  : (unified_fdm_nozzle <= 0.33 ? 9.0  : 10.0);
u_outer_r     = flow_r + wall; // 26.8 mm (53.6 mm OD — 20% slimmer than screw-collar modular shell)
u_th_core_r   = hose_major / 2 - 1.40; // 12.34 mm (< 12.55 mm minor radius so threaded_rod cuts full threads)
u_cone_r0     = hose_major / 2 + 0.20; // 13.94 mm washer retention pocket (matches hose_cut d = hose_major + 0.4)
u_wash_z0     = seat_depth - 3.10;     // 9.50 mm: 45-deg outward flare into washer pocket (zero overhang)
u_wash_z1     = u_wash_z0 + (u_cone_r0 - u_th_core_r); // 11.10 mm
u_cone_z0     = seat_depth - 1.20;     // 11.40 mm: 25.4 mm OD rubber washer seats on 45-deg cone at z = 12.64 mm
u_cone_z1     = u_cone_z0 + (u_cone_r0 - inlet_r);     // 16.34 mm: 45-deg self-supporting cone to 18 mm throat
u_exp_z0      = max(21.0, u_cone_z1 + 4.5);
u_exp_z1      = u_exp_z0 + expand_h;
u_gyr_z0      = u_exp_z1;
u_gyr_z1      = u_gyr_z0 + u_gyr_h;
u_hex_z0      = u_gyr_z1;
u_hex_z1      = u_hex_z0 + u_hex_h;
u_noz_z0      = u_hex_z1 + u_settle_h;
u_tip_z       = u_noz_z0 + nozzle_height + land_h;

// Bias the first sheets toward the distributor. Sampling this field on a grid can still
// leave local low points over open water; _u_sheet_roots() catches those after meshing.
function _unified_gyroid_field(x, y, z, gh, reinforce = true) =
    let(
        r = sqrt(x * x + y * y),
        s = min(1, max(0, z / gh)),
        k_xy = 360 / (0.5 * (u_gyr_c0 + u_gyr_c1)),
        kz0 = 0.76 * (360 / u_gyr_c0),
        kz1 = 0.76 * (360 / u_gyr_c1),
        pz = 35 + z * (kz0 + 0.5 * (kz1 - kz0) * s),
        d_dist = min([
            max(0, r - 2.95),
            max(0, abs(r - guide_exits[0]) - 0.54),
            max(0, abs(r - guide_exits[1]) - 0.54),
            max(0, (flow_r - 0.05) - r),
            max(0, min(abs(x), abs(y)) - 0.48)
        ]),
        bot_taper = max(0, (d_dist + 0.15) - z) * 1.15,
        top_rim = max(0, r - (flow_r - u_hex_w - 0.20)) * max(0, z - (gh - 1.5)) * 1.25,
        g_gyr = abs(sin(k_xy * x) * cos(k_xy * y) + sin(k_xy * y) * cos(pz) + sin(pz) * cos(k_xy * x))
                - (0.38 + 0.07 * s + top_rim) + bot_taper,
        // Solid 1.0 mm anchor ring [flow_r + 0.25 .. flow_r + 1.25] sits completely inside the 2.8 mm outer wall
        // (> 0.85 mm voxel size so 100% continuous, and > 0.25 mm past flow_r so zero r=24 micro-bubbles!)
        rad_clip = max(min(g_gyr, (flow_r + 0.25) - r), r - (flow_r + 1.25))
    )
    // The post finder needs the original field. For the sheet mesh, keep each
    // sample on its original side of the surface except for a near-zero dead
    // band. Move crossings away from corners that slice into sub-bead slivers.
    let(v = max(rad_clip, -0.35 - z, z - (gh + 0.10)),
        root_bias = 0.25 + 0.13 * max(0, min(1, (7 - z) / 3)))
    !reinforce ? v :
    z > 5.2 ? (v < -0.002 ? -0.33 + 0.14 * v : min(max(0.07, v), 0.40 + 0.12 * v)) :
    v < -0.002 ? min(v, -root_bias + 0.10 * v) : max(0.002, v);

// Honeycomb wall junctions (two per hex cell) inside the bore
function _u_hex_nodes() =
    let(p = u_hex_d + u_hex_w, n = ceil(flow_r / p) + 2)
    [for (j = [-n:n], i = [-n:n], s = [-1, 1])
        let(q = [p * (i + (abs(j) % 2) * 0.5), p * j * sqrt(3) / 2 + s * p / sqrt(3)])
        if (norm(q) < flow_r + 0.3) q];

// Height (above u_gyr_z0) of the first gyroid sheet directly below a honeycomb junction
// (undef where the junction sits over an open vertical gyroid channel: its walls arch in from the neighbours)
function _u_post_z(q, gh) =
    let(hit = [for (z = [gh - 0.7 : -0.1 : gh - 7]) if (_unified_gyroid_field(q.x, q.y, z, gh, false) < -0.20) z - 0.15])
    len(hit) > 0 ? hit[0] : undef;

// 2D honeycomb wall pattern fused to the outer shell
// Widen openings by 0.002 mm per side per step toward the entrance (0.024 mm max).
// Coincident edges otherwise fold sliver faces over the water passages in CGAL.
module _u_hex_walls(relief = 0) {
    pitch = u_hex_d + u_hex_w;
    n_hex = ceil(flow_r / pitch) + 2;
    difference() {
        circle(r = flow_r + 0.45, $fn = $preview ? 72 : 128);
        intersection() {
            circle(r = u_hex_trim_r - relief, $fn = $preview ? 72 : 128);
            union()
                for (j = [-n_hex:n_hex], i = [-n_hex:n_hex]) {
                    px = pitch * (i + (abs(j) % 2) * 0.5);
                    py = pitch * j * sqrt(3) / 2;
                    if (sqrt(px * px + py * py) <= u_hex_limit_r)
                        translate([px, py]) rotate(30) circle(r = (u_hex_d - 2 * relief) / sqrt(3), $fn = 6);
                }
        }
    }
}

// BOSL2 returns one copy of a corner per face. Group incident edges by position, not
// vertex index. Within the 53 mm bounding box these 0.001 mm bins fit in an exact
// integer (base 65536); the actual surface coordinates are never rounded.
function _u_corner_key(p) =
    (round(p.x * 1000) * 65536 + round(p.y * 1000)) * 65536 + round(p.z * 1000);

// Inspect only the first 5 mm, with a 2 mm margin for faces crossing the cut.
// Include almost-level edges (0.01 mm) where a whole ridge can start at once.
function _u_low_points(mesh) =
    let(v = mesh[0],
        edges = [for (f = mesh[1]) if (v[f[0]].z < 7)
                 for (i = [0:2]) let(p = v[f[i]])
                 if (p.z < 5 && norm([p.x, p.y]) < flow_r)
                     [_u_corner_key(p), p, v[f[(i + 1) % 3]].z]])
    [for (group = group_sort(edges, 0)) let(p = group[0][1])
        if (p.z < 0.01 + min([for (edge = group) edge[2]])) p];

// Lean a short permanent rib from the nearest vane, hub, spoke or shell to the
// underside of a sheet. Start within the solid, not on the roof of an open pore.
module _u_sheet_roots(mesh) {
    // Supplemental landing spots measured on the default 0.85 mm lattice with
    // PrusaSlicer 2.9.4 at 0.16/0.20 mm. Coordinates relative to the sheet base,
    // for thin ridges where a perimeter first appears ABOVE a geometric minimum.
    // Never reuse these on a different lattice or the coarser preview mesh.
    landings = $preview || unified_fdm_nozzle <= 0.33 ? [] : [
        [14.05, -3.44, 1.2], [-5.34, 8.75, 1.44], [8.78, 5.4, 1.44],
        [11.7, 7.97, 1.44], [-1.12, 20.93, 1.76], [-10.77, -13.0, 1.76],
        [-1.12, -19.0, 1.76], [-10.73, -19.99, 1.76], [-4.81, 1.22, 1.76],
        [2.11, -5.63, 1.8], [-5.57, 22.24, 1.92], [5.53, 12.44, 2.0],
        [-20.95, -7.32, 2.08], [1.96, -12.23, 2.08], [10.63, 3.09, 2.2],
        [-15.62, 9.63, 2.2], [12.31, -13.87, 2.24], [-20.86, -6.19, 2.24],
        [12.23, 12.96, 2.56], [3.08, 12.89, 2.72], [4.54, 12.26, 2.72],
        [11.25, 19.03, 2.8], [-10.6, 6.38, 3.0], [-7.32, -20.08, 3.0],
        [-17.46, 7.08, 3.2], [-2.21, 9.02, 3.52], [11.66, 15.7, 3.68],
        [-18.18, -9.03, 4.16], [-4.75, -5.58, 4.4]
    ];
    for (p = concat(_u_low_points(mesh), landings)) {
        q = [p.x, p.y];
        r = norm(q);
        anchors = [[0, q.y], [q.x, 0],
                   for (radius = [2.42, guide_exits[0], guide_exits[1], flow_r + 0.40])
                       radius * q / max(r, eps)];
        distances = [for (a = anchors) norm(q - a)];
        start = anchors[search(min(distances), distances)[0]];
        offset = q - start;
        if ((r > 2.85 || p.z > 0.4) && (norm(offset) > 0.42 || p.z > 0.22)) {
            depth = max(1.25, norm(offset) - p.z + 0.15);
            h = depth + p.z + 0.32; // overlap the first two layers
            translate([start.x, start.y, -depth])
                multmatrix([[1, 0, offset.x/h, 0], [0, 1, offset.y/h, 0],
                            [0, 0, 1, 0], [0, 0, 0, 1]])
                    cylinder(r = 0.42, h = h, $fn = 10);
        }
    }
}

// 3. Gridless shared-wall honeycomb.
module _u_honeycomb() {
    // Skip sites over open pores. Grow walls sideways from the remaining
    // posts and barrel in 45-degree steps over the first 3 mm.
    arch_n = 12;
    arch_dz = 0.25; // 12 equal steps over the 3 mm entrance
    nodes = [for (q = _u_hex_nodes()) let(z = norm(q) < flow_r - 0.3 ? _u_post_z(q, u_gyr_h) : undef)
        if (!is_undef(z)) [q.x, q.y, z]];
    translate([0, 0, u_hex_z0 + arch_n * arch_dz])
        linear_extrude(height = u_hex_h - arch_n * arch_dz, convexity = 12) _u_hex_walls();
    // 45-deg arches built from stacked steps
    for (k = [0 : arch_n - 1])
        translate([0, 0, u_hex_z0 + arch_dz * k])
            linear_extrude(height = arch_dz, convexity = 12)
            intersection() {
                _u_hex_walls((k - arch_n) * 0.002);
                union() {
                    for (q = nodes) translate([q.x, q.y]) circle(r = u_post_r + arch_dz * k, $fn = 8);
                    difference() {
                        circle(r = flow_r + 1, $fn = 96);
                        circle(r = flow_r - 0.15 - arch_dz * k, $fn = 96);
                    }
                }
            }
    vnf_polyhedron(vnf_join([for (q = nodes) if (q.z < u_gyr_h)
        move([q.x, q.y, u_gyr_z0 + q.z],
            linear_sweep(circle(r = u_post_r - 0.03, $fn = 8), height = u_gyr_h - q.z + 0.12, anchor = BOTTOM))]));
}

module unified_jet(inlet_only = false) {
    e_steps = $preview ? 24 : 48;
    n_steps = $preview ? 48 : 96;
    bevel_h = wall - lip;
    hub_r0 = 0.85;
    hub_r1 = 2.90;
    foot_r = 23.5; // 47.0 mm wide bed-anchor flange prevents tall-print wobble without a brim
    foot_top_z = 1.8 + (foot_r - socket_r); // 6.3 mm (45-deg taper into 38 mm fluted hose socket)
    st_z0 = u_cone_z1 + 0.05;               // 45-deg spoke leading edges start on the 18 mm throat wall just above the seat cone
    hub_start = st_z0 + 9.62; // let the diagonal spokes meet before closing the hub
    mouth_r0 = hose_major / 2 + 0.25;       // 45-deg lead-in bevel matching hose_cut()
    mouth_z1 = mouth_r0 - u_th_core_r;      // 1.65 mm

    union() {
        difference() {
            union() {
                // 1. Continuous monolithic outer shell (z = 0 hose foot -> z = u_tip_z 8 mm lip)
                rotate_extrude(convexity = 10, $fn = $preview ? 72 : 128) polygon(concat(
                    [[u_th_core_r, 0], [foot_r - 0.5, 0], [foot_r, 0.5],
                     [foot_r, 1.8], [socket_r, foot_top_z], [socket_r, u_exp_z0]],
                    [for (i = [1:e_steps]) let(t = i / e_steps)
                        [socket_r + (u_outer_r - socket_r) * guide_f(t), u_exp_z0 + expand_h * t]],
                    [[u_outer_r, u_noz_z0]],
                    [for (i = [1:n_steps]) let(
                        t = i / n_steps,
                        z = u_noz_z0 + nozzle_height * t,
                        r_in = flow_r - (flow_r - exit_r) * smooth5(t),
                        w_eff = min(wall, lip + (wall - lip) * (u_tip_z - z) / bevel_h))
                        [r_in + w_eff, z]],
                    [[exit_r + lip, u_tip_z], [exit_r, u_tip_z]],
                    [for (i = [n_steps:-1:0]) let(t = i / n_steps)
                        [flow_r - (flow_r - exit_r) * smooth5(t), u_noz_z0 + nozzle_height * t]],
                    [[flow_r, u_exp_z1]],
                    [for (i = [e_steps - 1:-1:0]) let(t = i / e_steps)
                        [inlet_r + (flow_r - inlet_r) * guide_f(t), u_exp_z0 + expand_h * t]],
                    [[inlet_r, u_cone_z1], [u_cone_r0, u_cone_z0],
                     [u_cone_r0, u_wash_z1], [u_th_core_r, u_wash_z0]]
                ));

                // 2. Fused 3-passage curved S-curve distributor + self-supporting radial spokes
                intersection() {
                    rotate_extrude(convexity = 6, $fn = $preview ? 72 : 128) polygon(concat(
                        [[0, st_z0 + 9.5], [9.4, st_z0 + 0.1]],
                        [for (i = [0:e_steps]) let(t = i / e_steps)
                            [inlet_r + (flow_r - inlet_r) * guide_f(t) + 0.45, u_exp_z0 + expand_h * t]],
                        [[flow_r + 0.45, u_gyr_z0 + 0.50], [0, u_gyr_z0 + 0.50]]
                    ));
                    union() {
                        for (a = [0, 90]) rotate([0, 0, a])
                            translate([0, 0, st_z0 + (u_gyr_z0 + 0.50 - st_z0) / 2])
                                cube([2 * u_outer_r, 0.96, u_gyr_z0 + 0.50 - st_z0], center = true);
                        // The diagonal spokes must still reach the outer vane when its
                        // four diagonal arch tips begin. Hold full reach through the
                        // first few layers of the tips, then taper back to the axis.
                        reach = inlet_r - 0.75;
                        hold_z = max(st_z0 + 8.9, u_exp_z0 + 4.5);
                        for (a = [45, 135]) rotate([0, 0, a])
                            rotate([90, 0, 0]) linear_extrude(height = 0.84, center = true)
                                polygon([[-inlet_r - 0.4, st_z0], [inlet_r + 0.4, st_z0],
                                         [inlet_r + 0.4, st_z0 + 1.4], [reach, st_z0 + 2.55], [reach, hold_z],
                                         [0, hold_z + reach], [-reach, hold_z], [-reach, st_z0 + 2.55],
                                         [-inlet_r - 0.4, st_z0 + 1.4]]);
                    }
                }

                rotate_extrude(convexity = 4, $fn = $preview ? 72 : 128) polygon(concat(
                    [[0, hub_start], [0, u_gyr_z0 + 0.50], [hub_r1, u_gyr_z0 + 0.50]],
                    [for (i = [e_steps:-1:0]) let(t = i / e_steps, z = u_exp_z0 + expand_h * t)
                        if (z >= hub_start) [hub_r0 + (hub_r1 - hub_r0) * guide_f(t), z]],
                    [[hub_r0, hub_start]]
                ));

                for (j = [0:1]) {
                    ri = guide_ri[j];
                    ro = guide_exits[j];
                    z_v_base = max(u_exp_z0, st_z0 + (9.5 - ri));
                    difference() {
                        rotate_extrude(convexity = 6, $fn = $preview ? 72 : 128) polygon(concat(
                            [for (i = [0:e_steps]) let(
                                t = i / e_steps, z = u_exp_z0 + expand_h * t,
                                f = guide_f(t), slope = (ro - ri) * guide_df(t) / expand_h,
                                w = (guide_wall + (1.08 - guide_wall) * f) * sqrt(1 + slope * slope))
                                [ri + (ro - ri) * f + w / 2, z]],
                            [[ro + 0.54, u_gyr_z0 + 0.50], [ro - 0.54, u_gyr_z0 + 0.50]],
                            [for (i = [e_steps:-1:0]) let(
                                t = i / e_steps, z = u_exp_z0 + expand_h * t,
                                f = guide_f(t), slope = (ro - ri) * guide_df(t) / expand_h,
                                w = (guide_wall + (1.08 - guide_wall) * f) * sqrt(1 + slope * slope))
                                [ri + (ro - ri) * f - w / 2, z]]
                        ));
                        translate([0, 0, u_exp_z0 - 1])
                            cylinder(r = flow_r, h = z_v_base - (u_exp_z0 - 1), $fn = 72);
                        for (a = [0:45:315]) rotate([0, 0, a + 22.5])
                            translate([ri + 3.5, 0, z_v_base])
                                rotate([0, -90, 0])
                                linear_extrude(height = ri + 5.0)
                                    polygon([[0, -ri], [ri * 1.15, 0], [0, ri]]);
                    }
                }

                if (!inlet_only) _u_honeycomb();
            }

            // Female US 3/4-11.5 NH hose thread matching fit_test.stl & base.stl
            // Ends inside the 45-deg outward washer pocket (u_wash_z1) so zero horizontal top overhang!
            translate([0, 0, -0.4])
                threaded_rod(d = hose_major, pitch = hose_pitch, l = u_wash_z1 + 0.30,
                             internal = true, blunt_start = true, bevel = false, anchor = BOTTOM,
                             $fn = $preview ? 72 : 128);
            // 45-deg mouth lead-in bevel at z = 0 matching hose_cut()
            translate([0, 0, -eps]) rotate([0, 0, 1.40625])
                cylinder(r1 = mouth_r0 + eps, r2 = u_th_core_r - 0.15,
                         h = mouth_z1 + 0.15 + eps, $fn = $preview ? 72 : 128);
            // 12 outer finger flutes above the 47 mm bed-anchor foot (45-deg entry & exit tapers)
            flute_z0 = foot_top_z + 0.4;
            for (a = [0:30:330]) rotate([0, 0, a])
                translate([socket_r + 1.4, 0, 0])
                intersection() {
                    translate([0, 0, flute_z0])
                        cylinder(r = 2.5, h = u_exp_z0 - flute_z0 + 4, $fn = 36);
                    translate([0, 0, flute_z0])
                        cylinder(r1 = 0, r2 = 20, h = 20, $fn = 36);
                    cylinder(r1 = u_exp_z0 + 2.5, r2 = 0, h = u_exp_z0 + 2.5, $fn = 36);
                }
        }

        // 4. Use the same sampled mesh to find low points and to build the part.
        if (!inlet_only) translate([0, 0, u_gyr_z0]) {
            vox_u = $preview ? 1.35 : (unified_fdm_nozzle <= 0.33 ? 0.70 : 0.85);
            sheet = isosurface(
                function(x, y, z) _unified_gyroid_field(x, y, z, u_gyr_h),
                [-INF, 0], bounding_box = [[-26.5, -26.5, -1.5], [26.5, 26.5, u_gyr_h + 1.5]],
                voxel_size = vox_u, exact_bounds = false);
            vnf_polyhedron(sheet, convexity = 12);
            _u_sheet_roots(sheet);
        }
    }
}

// Cut from the actual one-piece mesh, not a second approximation. After editing
// parameters, export unified first and point test_mesh at that binary STL.
// Export this sample with --backend=Manifold. The sleeve finishes 0.25 mm above
// the cut so the two top faces do not coincide.
test_mesh = "prints/unified.stl";
module overhang_test() {
    // At default dimensions 43.2 mm is a whole number of 0.16 and 0.20 mm
    // layers. Preserve the slice phase through both transitions. Include two rings.
    z0 = u_gyr_z0 - 1.8;
    h = u_gyr_h + 7;
    c = [9, 6];
    r_plug = 11.4;
    translate([-c.x, -c.y, -z0]) {
        intersection() {
            import(test_mesh, convexity = 12);
            translate([c.x, c.y, z0]) cylinder(r = r_plug - 0.5, h = h, $fn = 90);
        }
        translate([c.x, c.y, z0]) difference() {
            cylinder(r = r_plug, h = h + 0.25, $fn = 96);
            // Stagger the sleeve facets to avoid collinear cuts across adjacent arch steps.
            translate([0, 0, -1]) rotate([0, 0, 0.9])
                cylinder(r = r_plug - 1.2, h = h + 2, $fn = 97);
        }
    }
}

if      (PART == "base")            base_section();
else if (PART == "fit_test")        fit_test();
else if (PART == "annular")         annular_distributor();
else if (PART == "gyroid")          gyroid_puck();
else if (PART == "sleeve")          straw_sleeve();
else if (PART == "nozzle")          nozzle_cone();
else if (PART == "unified")         unified_jet();
else if (PART == "inlet_test") intersection() {
    unified_jet(inlet_only = true); // Full-width threads, washer cone and vane starts in production orientation.
    translate([-40, -40, -1]) cube([80, 80, u_exp_z0 + 11]);
}
else if (PART == "overhang_test")   overhang_test();
else if (PART == "unified_section") difference() {
    unified_jet();
    translate([-50, -50, -1]) cube([100, 50, u_tip_z + 2]);
}
else if (PART == "assembly")        layout();
else if (PART == "exploded")        layout(true);
else if (PART == "section")         difference() {
    layout();
    translate([-50, -50, -(base_h - joint_overlap) - 1]) cube([100, 50, base_h - joint_overlap + tip_z + 2]);
}
else assert(false, str("Unknown PART: ", PART));
