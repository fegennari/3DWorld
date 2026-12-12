// 3D World - Building Decal Addition and Drawing
// by Frank Gennari 12/8/26

#include "3DWorld.h"
#include "function_registry.h"
#include "buildings.h"
#include "city.h" // for object_model_loader_t
#include "profiler.h"
#include "openal_wrap.h"

extern bool disable_blood;
extern int player_in_basement;

int get_toilet_paper_nm_id();
void record_building_damage(float damage);


// spraypaint, markers, bullet holes, and decals

bool line_int_cube_get_t(point const &p1, point const &p2, cube_t const &cube, float &tmin) {
	float tmin0(0.0), tmax0(1.0);
	if (get_line_clip(p1, p2, cube.d, tmin0, tmax0) && tmin0 < tmin) {tmin = tmin0; return 1;}
	return 0;
}
template<typename T> bool line_int_cubes_get_t(point const &p1, point const &p2, vector<T> const &cubes, float &tmin, cube_t &target) { // cube_t, cube_with_ix_t, etc.
	bool had_int(0);

	for (T const &c : cubes) {
		if (line_int_cube_get_t(p1, p2, c, tmin)) {target = c; had_int = 1;}
	}
	return had_int;
}
template <unsigned NDIM> vector3d get_normal_for_ray_cube_int(point const &p, cube_t const &c, float tolerance) {
	vector3d n;

	for (unsigned d = 0; d < NDIM; ++d) { // find the closest intersecting cube edge, which will determine the normal vector
		if (fabs(p[d] - c.d[d][0]) < tolerance) {n[d] = -1.0; break;} // test low  edge
		if (fabs(p[d] - c.d[d][1]) < tolerance) {n[d] =  1.0; break;} // test high edge
	}
	return n;
}
vector3d get_normal_for_ray_cube_int_xy (point const &p, cube_t const &c, float tolerance) {return get_normal_for_ray_cube_int<2>(p, c, tolerance);}
vector3d get_normal_for_ray_cube_int_xyz(point const &p, cube_t const &c, float tolerance) {return get_normal_for_ray_cube_int<3>(p, c, tolerance);}

class paint_manager_t : public paint_draw_t { // for paint on exterior walls/windows, viewed from inside the building
	building_t const *paint_bldg = nullptr;
public:
	bool have_paint_for_building() const { // only true if the building contains the player
		return (paint_bldg && (have_any_sp() || !marker_qbd.empty() || !bullet_qbd.empty()) && paint_bldg->bcube.contains_pt(get_camera_building_space()));
	}
	quad_batch_draw &get_paint_qbd_for_bldg(building_t const *const building, bool is_marker, bool is_bullet, unsigned emissive_color_id) {
		if (building != paint_bldg) { // paint switches to this building
			clear();
			paint_bldg = building;
		}
		return get_paint_qbd(is_marker, is_bullet, emissive_color_id);
	}
};

paint_manager_t ext_paint_manager;
bool have_buildings_ext_paint() {return ext_paint_manager.have_paint_for_building();}
void draw_buildings_ext_paint(shader_t &s) {ext_paint_manager.draw_paint(s);}
float get_paint_max_radius(bool is_spraypaint, bool is_bullet) {return (is_spraypaint ? 2.0 : (is_bullet ? 0.06 : 0.035))*CAMERA_RADIUS;}

float get_paint_radius(point const &source, point const &hit_pos, bool is_spraypaint, bool is_bullet) { // for spray paint, markers, and bullets
	float const max_radius(get_paint_max_radius(is_spraypaint, is_bullet));
	return (is_spraypaint ? min(max_radius, max(0.05f*max_radius, 0.1f*p2p_dist(source, hit_pos))) : max_radius); // modified version of get_spray_radius()
}
vector3d get_coll_normal(unsigned dim, vector3d const &line_dir) {
	vector3d normal;
	normal[dim] = -SIGN(line_dir[dim]); // normal is opposite of ray dir in this dim
	return normal;
}

unsigned remove_nearby_quads(point const &pos, float dist, quad_batch_draw &qbd) {
	unsigned num_removed(0);
	assert((qbd.verts.size() % 6) == 0); // must be quads represented as 6 triangles

	for (unsigned i = 0; i < qbd.verts.size(); i += 6) { // iterate by quads
		point center;
		for (unsigned n = 0; n < 6; ++n) {center += qbd.verts[i+n].v;}
		center /= 6.0; // average of 6 verts
		if (!dist_less_than(center, pos, dist)) continue;
		unsigned const ix0(qbd.verts.size() - 6);
		for (unsigned n = 0; n < 6; ++n) {qbd.verts[i+n] = qbd.verts[ix0+n];} // overwrite with end verts
		qbd.verts.resize(ix0); // remove end verts
		++num_removed;
	} // for i
	return num_removed;
}

// spraypaint/marker/eraser/bullet hole
bool building_t::apply_paint(point const &pos_, vector3d const &dir_, colorRGBA const &color, unsigned emissive_color_id, room_object const obj_type, point *hit_pos) {
	point pos(pos_);
	vector3d dir(dir_);
	maybe_inv_rotate_pos_dir(pos, dir);
	bool const is_spraypaint(obj_type == TYPE_SPRAYCAN), is_marker(obj_type == TYPE_MARKER), is_eraser(obj_type == TYPE_ERASER), is_bullet(obj_type == TYPE_HANDGUN);
	assert(is_spraypaint || is_marker || is_eraser || is_bullet); // only these object types are supported
	// find intersection point and normal; assumes pos is inside the building
	assert(has_room_geom());
	float const max_dist((is_spraypaint ? 16.0 : (is_bullet ? 100.0 : 3.0))*CAMERA_RADIUS), tolerance(0.01*get_wall_thickness());
	vector3d const delta(max_dist*dir);
	point const pos2(pos + delta);
	float tmin(1.0);
	bool on_glass(0);
	vector3d normal;
	cube_t target;
	colorRGBA const int_wall_color(WHITE); // use white for walls because we want the interior color, not the paint color
	colorRGBA hit_color(WHITE); // used for bullet holes

	for (unsigned d = 0; d < 2; ++d) {
		if (line_int_cubes_get_t(pos, pos2, interior->walls[d], tmin, target)) {
			normal    = get_coll_normal(d, dir);
			hit_color = int_wall_color;
		}
		if (is_pos_in_pg_or_backrooms(pos) && line_int_cubes_get_t(pos, pos2, interior->room_geom->pgbr_walls[d], tmin, target)) {
			normal    = get_coll_normal(d, dir);
			hit_color = LT_GRAY;
		}
	}
	for (cube_t const &c : interior->floors) {
		if (line_int_cube_get_t(pos, pos2, c, tmin)) {target = c; normal =  plus_z; hit_color = get_avg_floor_color(c);}
	}
	for (cube_t const &c : interior->ceilings) {
		if (line_int_cube_get_t(pos, pos2, c, tmin)) {target = c; normal = -plus_z; hit_color = get_avg_ceil_color (c);}
	}
	// check closed opaque interior doors
	for (door_t const &d : interior->doors) {
		if (d.can_see_through()) continue;
		cube_t door(d.get_true_bcube());
		if (!line_int_cube_get_t(pos, pos2, door, tmin)) continue;
		target    = door;
		normal    = get_coll_normal(d.dim, dir);
		hit_color = WHITE; // assume interior doors are white
	}
	// check for rugs, pictures, and whiteboards, which can all be painted over; also check for walls from closets
	vect_room_object_t &objs(interior->room_geom->objs);
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators
	float const floor_spacing(get_window_vspace());
	bool const is_wall(normal.x != 0.0 || normal.y != 0.0), is_floor(normal == plus_z), is_ceil(normal == -plus_z);
	bool walls_blocked(0);
	room_object_t *target_obj=nullptr;
	float target_obj_tmin(0.0);
	int spark_obj_id(-1);

	for (auto i = objs.begin(); i != objs_end; ++i) {
		room_object const type(i->type);
		unsigned const obj_ix(i - objs.begin());
		float const pre_tmin(tmin);

		if ((is_wall  && (type == TYPE_PICTURE || type == TYPE_WBOARD || type == TYPE_MIRROR || type == TYPE_DRESS_MIR || type == TYPE_VENT)) ||
			(is_floor && (type == TYPE_RUG || type == TYPE_FLOORING)) || (is_ceil && type == TYPE_VENT) ||
			(type == TYPE_POOL_TILE && i->shape == SHAPE_CUBE) || type == TYPE_ROCK_WALL)
		{
			if (!line_int_cube_get_t(pos, pos2, *i, tmin)) continue;
			target = *i; // Note: we only need to update tmin and target; normal should be unchanged

			if (type == TYPE_PICTURE || type == TYPE_RUG) { // record pictures and rugs as they can be damaged
				target_obj      = &*i;
				target_obj_tmin = tmin;
			}
			else {
				if (is_bullet && (type == TYPE_MIRROR || type == TYPE_DRESS_MIR)) {break_room_object(*i, obj_ix, i->zc());} // even if not the first object hit?
				hit_color = i->get_color();
			}
		}
		else if (type == TYPE_CLOSET) {
			if (!line_int_cube_get_t(pos, pos2, *i, tmin)) continue;
			point const cand_p_int(pos + tmin*delta);

			if (i->is_open()) { // exclude open doors
				cube_t door(get_open_closet_door(*i));
				door.expand_in_dim(i->dim, 0.5*get_wall_thickness());
				if (line_int_cube_get_t(pos, pos2, door, tmin)) {tmin = pre_tmin; continue;} // restore tmin and skip
			}
			normal    = get_normal_for_ray_cube_int_xy(cand_p_int, *i, tolerance); // should always return a valid normal
			target    = *i;
			hit_color = int_wall_color; // wall hit color
		}
		else if (type == TYPE_STALL || type == TYPE_CUBICLE) { // Note: fishtank doesn't really work and can be moved or taken
			if (is_bullet) {
				cube_t cubes[8];
				unsigned num_cubes(0);
				if (type == TYPE_STALL) {num_cubes = get_stall_detail_cubes(*i, cubes);}
				else { // cubicle
					get_cubicle_parts(*i, cubes, cubes+2, cubes[4], cubes+5);
					num_cubes = 8;
				}
				for (unsigned n = 0; n < num_cubes; ++n) {
					if (!line_int_cube_get_t(pos, pos2, cubes[n], tmin)) continue;
					normal = get_normal_for_ray_cube_int_xy((pos + tmin*delta), cubes[n], tolerance);
					target = cubes[n]; hit_color = i->color;
				}
			}
			else {
				cube_t c(*i);

				if (type == TYPE_STALL && i->shape != SHAPE_SHORT) { // toilet stall, clip cube to wall height
					float const dz(c.dz());
					c.z2() -= 0.35*dz; c.z1() += 0.15*dz;
				}
				float tmin0(tmin);
				if (!line_int_cube_get_t(pos, pos2, c, tmin0)) continue;
				if (i->contains_pt(pos))                       continue; // inside stall/cubicle, can't paint the exterior
				vector3d const n(get_normal_for_ray_cube_int_xy((pos + tmin0*delta), c, tolerance)); // should always return a valid normal
				if (n[i->dim] != 0) {walls_blocked = 1; continue;} // only the side walls count; avoids dealing with open doors
				tmin = tmin0; normal = n; target = c; hit_color = i->color;
			}
		}
		else if ((type == TYPE_STAIR_WALL && !(i->flags & RO_FLAG_HAS_EXTRA)) || // plaster (non-lattice stair wall)
			type == TYPE_WINDOW || type == TYPE_PG_WALL || ((type == TYPE_PG_PILLAR || type == TYPE_OFF_PILLAR) && i->shape == SHAPE_CUBE) ||
			type == TYPE_FALSE_DOOR || type == TYPE_SHELF_WALL || type == TYPE_VENDING || type == TYPE_INT_WINDOW /*|| type == TYPE_SIGN*/) // sign text overlays don't work
		{
			if (!line_int_cube_get_t(pos, pos2, *i, tmin)) continue;
			point const hit_pos(pos + tmin*delta);
			normal    = get_normal_for_ray_cube_int_xy(hit_pos, *i, tolerance); // should always return a valid normal
			target    = *i;
			hit_color = i->get_color();
			on_glass |= (type == TYPE_INT_WINDOW); // okay if we hit something else later
			
			if (is_bullet && type == TYPE_INT_WINDOW) { // add bullet hole/cracks to window
				// Note: this is a candidate, but we can say the bullet went through another object to hit the window
				cube_t window(*i);

				if (window.z1() >= ground_floor_z1 && window.dz() > floor_spacing) { // not in the mall; split window by floor
					int const floor_ix(floor((hit_pos.z - window.z1())/floor_spacing));
					window.z1() = window.z1() + floor_ix*floor_spacing;
					window.z2() = window.z1() + floor_spacing;
				}
				interior->room_geom->add_window_crack_lines(hit_pos, window, i->dim, 0.33*get_trim_thickness());
			}
		}
		else if (is_bullet) { // bullets are small and can hit smaller objects
			if (i->type == TYPE_METAL_BAR || i->type == TYPE_LOCKER || i->type == TYPE_FCABINET || i->type == TYPE_MWAVE || type == TYPE_BRK_PANEL || type == TYPE_FURNACE ||
				(i->type == TYPE_DUCT && i->shape == SHAPE_CUBE) || type == TYPE_SERVER || type == TYPE_SAFE || type == TYPE_IBEAM || type == TYPE_HVAC_UNIT ||
				type == TYPE_VENDING || type == TYPE_FOOD_TRAY || (type == TYPE_KITCH_APP && i->item_flags == KCA_LP_FRIDGE) /*battery*/
				/*|| i->is_metal_model()*/) // TYPE_MACHINE? TYPE_COM_FRIDGE? TYPE_BOILER?
			{ // add sparks
				if (!line_int_cube_get_t(pos, pos2, *i, tmin)) continue;
				normal    = get_normal_for_ray_cube_int_xyz((pos + tmin*delta), *i, tolerance); // should always return a valid normal
				target    = *i;
				hit_color = colorRGBA((i->get_color() + WHITE)*0.5, 2.0); // make lighter and set alpha=2.0 as special flag for spark emitter
				spark_obj_id = obj_ix;
			}
			else if (i->is_tv_or_monitor() && line_int_cube_get_t(pos, pos2, *i, tmin)) { // can break
				break_room_object(*i, obj_ix, i->zc()); // even if not the first object hit?
			}
		}
	} // for i
	for (auto i = interior->elevators.begin(); i != interior->elevators.end(); ++i) { // check elevators
		float tmin0(tmin);
		if (!line_int_cube_get_t(pos, pos2, *i, tmin0)) continue;
		if (i->contains_pt(pos)) {walls_blocked = 1;    continue;} // can't spraypaint the outside of the elevator when standing inside it
		vector3d const n(get_normal_for_ray_cube_int_xy((pos + tmin0*delta), *i, tolerance)); // should always return a valid normal
		if (n[i->dim] == (i->dir ? 1.0 : -1.0)) {walls_blocked = 1; continue;} // skip elevator opening, even if not currently open
		tmin = tmin0; normal = n; target = *i; hit_color = int_wall_color; // interior wall hit
	} // for i
	for (auto i = interior->stairwells.begin(); i != interior->stairwells.end(); ++i) { // check stairs
		if (!i->is_u_shape() && !i->has_walled_sides()) continue; // no walls, skip
		// expand by wall half-width; see building_t::add_stairs_and_elevators()
		cube_t c(*i);
		c.expand_by_xy(i->get_wall_hwidth(floor_spacing)); // wall half width
		float tmin0(tmin);
		if (!line_int_cube_get_t(pos, pos2, c, tmin0)) continue;
		if (c.contains_pt(pos)) {walls_blocked = 1; continue;} // can't spraypaint the outside of the stairs when standing inside them
		vector3d const n(get_normal_for_ray_cube_int_xy((pos + tmin0*delta), c, tolerance)); // should always return a valid normal

		if (i->is_u_shape()) {
			if (n[i->dim] == (i->dir ? -1.0 : 1.0)) {walls_blocked = 1; continue;} // skip stairs opening
		}
		else if (i->has_walled_sides()) {
			// Note: we skip the end for SHAPE_WALLED and only check the sides because it depends on the floor we're on
			if (n[i->dim] != 0) {walls_blocked = 1; continue;} // skip stairs opening, either side
		}
		else {assert(0);} // unsupported stairs type
		tmin = tmin0; normal = n; target = c; hit_color = int_wall_color; // interior wall hit
	} // for i
	// check exterior walls; must be done last; okay to add spraypaint and markers over windows but not over doors since they can be opened
	cube_t const part(get_part_containing_pt(pos));
	float tmin0(0.0), tmax0(1.0);
	bool exterior_wall(0);

	if (get_line_clip(pos, pos2, part.d, tmin0, tmax0) && tmax0 < tmin) { // part edge is the closest intersection point
		// check other parts to see if ray continues into them; if not, it exited the building; this implementation isn't perfect but should be close enough
		point const cand_p_int(pos + tmax0*delta);
		bool found(0);

		for (auto p = parts.begin(); p != get_real_parts_end(); ++p) {
			if (*p == part || !p->contains_pt_exp(cand_p_int, tolerance)) continue; // ray does not continue into this new part
			if (check_line_clip(cand_p_int, pos2, p->d)) {found = 1; break;} // ray continues into this part
		}
		if (!found) { // ray has exited the building
			vector3d const n(-get_normal_for_ray_cube_int_xy(cand_p_int, part, tolerance)); // negate the normal because we're looking for the exit point from the cube

			if (n != zero_vector) {
				float const radius(get_paint_radius(pos, cand_p_int, is_spraypaint, is_bullet));
				bool hit_ext_door(0);

				for (auto const &d : doors) {
					if (d.get_bcube().contains_pt_exp(cand_p_int, radius)) {hit_ext_door = 1; break;}
				}
				if (!hit_ext_door) {tmin = tmax0; normal = n; target = part; hit_color = int_wall_color; exterior_wall = 1;}

				if (!hit_ext_door && is_bullet && (normal.x != 0.0 || normal.y != 0.0)) { // check for windows
					bool const dim(fabs(normal.x) < fabs(normal.y));
					float const wall_thick(get_wall_thickness());
					float const window_h_border(WINDOW_BORDER_MULT*get_window_h_border()), window_v_border(WINDOW_BORDER_MULT*get_window_v_border()); // (0, 1) range
					vect_vnctcc_t const &wall_quad_verts(get_all_drawn_window_verts_as_quads());

					for (unsigned i = 0; i < wall_quad_verts.size(); i += 4) { // iterate over each quad
						if (fabs(wall_quad_verts[i].v[dim] - cand_p_int[dim]) > wall_thick) continue; // window not on this wall
						cube_t c;
						float tx1, tx2, tz1, tz2;
						if (!get_wall_quad_window_area(wall_quad_verts, i, c, tx1, tx2, tz1, tz2)) continue;
						if ((c.dy() < c.dx()) != dim) continue; // wrong dim
						cube_t c_exp(c);
						c_exp.expand_in_dim(dim, wall_thick); // expand to nonzero area
						if (!c_exp.contains_cube(cand_p_int)) continue; // not inside wall
						float const window_width(c.get_sz_dim(!dim)/(tx2 - tx1)), window_height(c.dz()/(tz2 - tz1)); // window_height should be equal to window_vspacing
						float const border_xy(window_width*window_h_border), border_z(window_height*window_v_border);
						cube_t window(c_exp); // copy dim <dim>

						for (float z = tz1; z < tz2; z += 1.0) { // each floor
							float const bot_edge(c.z1() + (z - tz1)*window_height);
							set_cube_zvals(window, (bot_edge + border_z), (bot_edge + window_height - border_z)); // subtract off border to get interior/open part of window

							for (float xy = tx1; xy < tx2; xy += 1.0) { // windows along each wall
								float const low_edge(c.d[!dim][0] + (xy - tx1)*window_width);
								window.d[!dim][0] = low_edge + border_xy; // subtract off border to get interior/open part of window
								window.d[!dim][1] = low_edge + window_width - border_xy;
								if (!window.contains_pt(cand_p_int)) continue;
								interior->room_geom->add_window_crack_lines(cand_p_int, window, dim, 0.33*get_trim_thickness());
								on_glass = 1;
								break;
							} // for xy
						} // for z
					} // for i
				}
			}
		}
	}
	for (cube_t const &w : interior->int_windows) { // check interior windows
		if (line_int_cube_get_t(pos, pos2, w, tmin)) {
			bool const dim(w.dy() < w.dx());
			target    = w;
			normal    = get_coll_normal(dim, dir);
			hit_color = GLASS_COLOR;
			on_glass  = 1;
		}
	}
	if (line_int_cubes_get_t(pos, pos2, interior->room_geom->glass_floors, tmin, target)) { // check glass floors last
		normal    = get_coll_normal(2, dir); // Z
		hit_color = GLASS_COLOR;
		on_glass  = 1;
	}
	if (hit_pos) {*hit_pos = pos + tmin*delta;}
	if (normal == zero_vector)            return 0; // no walls, ceilings, floors, etc. hit
	if (walls_blocked && normal.z == 0.0) return 0; // can't spraypaint walls through elevator, stairs, etc.
	point p_int(pos + tmin*delta);
	if (check_line_intersect_doors(pos, p_int, 1))       return 0; // blocked by door, no paint; can't add paint over door in case door is opened; inc_open=1
	if (has_pool() && interior->pool.contains_pt(p_int)) return 0; // can't use in the pool; what about handgun?
	float const radius(get_paint_radius(pos, p_int, is_spraypaint, is_bullet));
	static double next_sound_time(0.0);
	if (on_glass) {hit_color.A = 0.5;} // higher alpha for glass

	if (is_eraser) { // erase mode; only applies to marker
		unsigned num_removed(remove_nearby_quads(p_int, radius, interior->room_geom->decal_manager.paint_draw[exterior_wall].get_paint_qbd(1, 0, emissive_color_id))); // is_marker=1
		if (exterior_wall) {max_eq(num_removed, remove_nearby_quads(p_int, radius, ext_paint_manager.get_paint_qbd_for_bldg(this, 1, 0, emissive_color_id)));} // is_marker=1
		if (num_removed == 0) return 0;
		register_achievement("Tampering with Evidence");
		record_building_damage(-0.1*num_removed); // doesn't perfectly cancel damage

		if (tfticks > next_sound_time) { // play sound if sprayed/marked, but not too frequently; marker has no sound
			gen_sound_thread_safe_at_player(SOUND_SLIDING, 0.25, 1.4);
			next_sound_time = tfticks + 0.5*TICKS_PER_SECOND;
		}
		return 1;
	}
	p_int += 0.01*radius*normal; // move slightly away from the surface
	assert(get_bcube_inc_extensions().contains_pt(p_int));

	if (is_bullet && hit_color.A > 1.0) { // bullet hit metal
		assert((unsigned)spark_obj_id < objs.size());
		interior->room_geom->particle_manager.add_at_point(p_int, 0.15*radius, normal, 0.0025, 20, 25, PART_EFFECT_SPARK, spark_obj_id);
		hit_color.A = 1.0; // should this use a different texture such as a black flare? it doesn't look as good
	}
	float const max_radius(get_paint_max_radius(is_spraypaint, is_bullet));
	unsigned const dim(get_max_dim(normal)), d1((dim+1)%3), d2((dim+2)%3);

	// check that entire circle is contained in the target
	for (unsigned e = 0; e < 2; ++e) {
		unsigned const d(e ? d2 : d1);
		if (p_int[d] - 0.9*radius < target.d[d][0] || p_int[d] + 0.9*radius > target.d[d][1]) return 0; // extends outside the target surface in this dim
	}
	static point last_p_int;
	if (dist_less_than(p_int, last_p_int, 0.25*radius)) return 1; // too close to previous point, skip (to avoid overlapping sprays at the same location); still return 1
	last_p_int = p_int;
	vector3d dir1, dir2; // unit vectors
	dir1[d1] = 1.0; dir2[d2] = 1.0;
	float const winding_order_sign(-SIGN(normal[dim])); // make sure to invert the winding order to match the normal sign
	// Note: interior spraypaint draw uses back face culling while exterior draw does not; invert the winding order for exterior quads so that they show through windows correctly
	vector3d const dx(radius*dir1*winding_order_sign*(exterior_wall ? -1.0 : 1.0));
	float const alpha((is_spraypaint && radius > 0.5*max_radius) ? (1.0 - (radius - 0.5*max_radius)/max_radius) : 1.0); // 0.5 - 1.0
	colorRGBA paint_color(((emissive_color_id > 0) ? WHITE : color), alpha); // color is always white if emissive
	tex_range_t tr; // starts with default value

	if (is_bullet) {
		paint_color = paint_color.modulate_with(hit_color); // bullet hole is tinted by the color of the material it hit
		static unsigned orient(0);
		orient = (orient +1) & 3; // cycle through orients
		if (orient & 1) {swap(tr.x1, tr.x2);} // MX
		if (orient & 2) {swap(tr.y1, tr.y2);} // MY
	}
	quad_batch_draw &qbd(interior->room_geom->decal_manager.paint_draw[exterior_wall].get_paint_qbd(is_marker, is_bullet, emissive_color_id));
	qbd.add_quad_dirs(p_int, dx, radius*dir2, paint_color, normal, tr); // add interior/exterior paint
	if (on_glass) {qbd.add_quad_dirs(p_int, -dx, radius*dir2, paint_color, -normal, tr);} // draw on both sides of glass

	if (exterior_wall) { // add exterior paint only; will be drawn after building interior, but without iterior lighting, so it will be darker
		ext_paint_manager.get_paint_qbd_for_bldg(this, is_marker, is_bullet, emissive_color_id).add_quad_dirs(p_int, dx, radius*dir2, paint_color, normal, tr);
	}
	if (tfticks > next_sound_time && !is_bullet) { // play sound if sprayed/marked, but not too frequently; marker has no sound
		gen_sound_thread_safe_at_player((is_spraypaint ? (int)SOUND_SPRAY : ((color == WHITE) ? (int)SOUND_SCRATCH : (int)SOUND_SQUEAK)), 0.25); // spraypaint, chalk, marker
		if (is_spraypaint) {register_building_sound(pos, 0.1);}
		next_sound_time = tfticks + double(is_spraypaint ? 0.5 : 0.25)*TICKS_PER_SECOND;
	}
	record_building_damage(is_spraypaint ? 1.0 : (is_bullet ? 10.0 : 0.1)); // spraypaint does more damage than markers, and bullets do the most damage
	if (target_obj != nullptr && tmin == target_obj_tmin) {target_obj->flags |= RO_FLAG_BROKEN;} // damage pictures and rugs
	return 1;
}

point line_line_int_2d(point const &p1, point const &p2, point const &l1, point const &l2, int dim) {
	unsigned const d1((dim+1)%3), d2((dim+2)%3);
	float const p1a(p1[d1]), p1b(p1[d2]), p2a(p2[d1]), p2b(p2[d2]);
	float const l1a(l1[d1]), l1b(l1[d2]), l2a(l2[d1]), l2b(l2[d2]);
	float const ua(p2a - p1a), ub(p2b - p1b), va(l2a - l1a), vb(l2b - l1b), wa(l1a - p1a), wb(l1b - p1b);
	float const denom(ua*vb - ub*va); // cross product
	if (denom == 0.0f) return p2; // parallel
	float const s((wa*vb - wb*va) / denom), t((wa*ub - wb*ua) / denom);
	if (s >= 0.0f && s <= 1.0f && t >= 0.0f && t <= 1.0f) {return (p1 + s*(p2 - p1));} // segments intersect
	return p2;
}
void building_room_geom_t::add_window_crack_lines(point const &hit_pos, cube_t const &window, int dim, float thickness) {
	point center(hit_pos);
	center[dim] = window.get_center_dim(dim); // inside the glass
	crack_cluster_t cc(window, center, dim);
	static rand_gen_t rgen;
	float const dmax(window.dx() + window.dy() + window.dz()); // larger than max ray length
	unsigned const d1((dim+1)%3), d2((dim+2)%3);
	unsigned const num_crack_lines(6 + (rgen.rand() % 5)); // 6-10
	cc.end_pts.reserve(num_crack_lines);
	color_wrapper cw(colorRGBA(GLASS_COLOR, 1.0)); // opaque

	for (unsigned n = 0; n < num_crack_lines; ++n) {
		vector3d rdir, dir, tangent;

		if (n < 4) { // evenly spaced with random variation, to guarantee max angle is less than ~120 degrees
			float const theta(0.25*TWO_PI*(n + rgen.rand_uniform(-0.33, 0.33)));
			rdir.assign(cos(theta), sin(theta), 0.0);
		}
		else {rdir = rgen.signed_rand_vector_spherical_xy();} // random angle/dir
		dir[d1] = rdir.x;
		dir[d2] = rdir.y;
		tangent[d1] = -rdir.y;
		tangent[d2] =  rdir.x;
		vector3d const dir2(0.5*thickness*rgen.rand_uniform(0.8, 1.25)*tangent); // set linewidth
		point p1(center), p2(center + dmax*dir);
		bool const ret(do_line_clip(p1, p2, window.d));
		assert(ret);

		// check existing clusters and clip lines to previous cracks
		for (crack_cluster_t const &c : crack_clusters) {
			if ((int)c.dim != dim || c.window != window) continue; // different window
			for (point const &l2 : c.end_pts) {p2 = line_line_int_2d(p1, p2, c.center, l2, dim);}
		}
		cc.end_pts.push_back(p2);
		// add quad verts for crack line
		point pts[4];
		pts[0] = pts[3] = p1;
		pts[1] = pts[2] = p2;
		pts[0] -= dir2; pts[1] -= dir2;
		pts[2] += dir2; pts[3] += dir2;
		decal_manager.crack_qbd.add_quad_pts(pts, cw, plus_z); // TODO: two faces for normal in +/- dir?
	} // for n
	crack_clusters.push_back(cc);
}

void remove_quads_in_bcube_from_qbd(cube_t const &c, quad_batch_draw &qbd) {
	unsigned const num_verts(qbd.verts.size());
	assert((num_verts % 6) == 0); // must be quads formed from pairs of triangles

	for (unsigned n = 0; n < num_verts; n += 6) { // iterate over quads
		point center;
		for (unsigned m = 0; m < 6; ++m) {center += qbd.verts[n+m].v;}
		if (!c.contains_pt(center/6.0)) continue;
		for (unsigned m = 0; m < 6; ++m) {qbd.verts[n+m].v = zero_vector;} // move all points to the origin to remove this quad
	} // for n
}
void building_t::remove_paint_in_cube(cube_t const &c, bool inc_bullet_holes) const { // for whiteboards, pictures, etc.; erases spraypaint, markers, and bullet holes
	if (!has_room_geom()) return;

	for (unsigned exterior_wall = 0; exterior_wall < 2; ++exterior_wall) {
		paint_draw_t &pd(interior->room_geom->decal_manager.paint_draw[exterior_wall]);
		remove_quads_in_bcube_from_qbd(c, pd.marker_qbd);
		if (inc_bullet_holes) {remove_quads_in_bcube_from_qbd(c, pd.bullet_qbd);}
		for (unsigned n = 0; n <= NUM_SP_EMISSIVE_COLORS; ++n) {remove_quads_in_bcube_from_qbd(c, pd.sp_qbd[n]);}
	}
}

void building_t::add_blood_decal(point const &pos, float radius, colorRGBA const &color) {
	bool const is_blood(color == WHITE); // else insect guts; here WHITE represents real red blood, while any other color is something custom
	if (disable_blood && is_blood) return; // disable_blood only applies to red blood, not bug guts
	if (point_in_water_area(pos))  return; // no blood decal under the water
	assert(has_room_geom());
	float zval(pos.z);
	if (!get_zval_of_floor(pos, radius, zval)) return; // no suitable floor found
	// Note: blood is never cleared and will continue to accumulate in the current building
	interior->room_geom->decal_manager.add_blood_or_stain(point(pos.x, pos.y, zval), radius, color, is_blood);
	interior->room_geom->modified_by_player = 1; // make sure blood stays in this building
	record_building_damage(is_blood ? 100.0 : 1.0); // blood is a mess to clean up; bug guts less so (though damage will be reset on player death anyway)
}

void building_t::add_broken_glass_to_floor(point const &pos, float radius) {
	assert(has_room_geom());
	float zval(pos.z);
	if (!get_zval_of_floor(pos, radius, zval)) return; // no suitable floor found
	static rand_gen_t rgen;
	add_broken_glass_decal(point(pos.x, pos.y, zval), radius, rgen);
}
void building_t::add_broken_glass_decal(point const &pos, float radius, rand_gen_t &rgen) {
	assert(has_room_geom());
	float const angle(TWO_PI*rgen.rand_float()); // use a random rotation
	vector3d const v1(sin(angle), cos(angle), 0.0), v2(cross_product(v1, plus_z));
	interior->room_geom->decal_manager.glass_qbd.add_quad_dirs(pos, v1*radius, v2*radius, WHITE, plus_z); // Note: never cleared
}

// stains

colorRGBA get_liquid_food_color(rand_gen_t &rgen) {
	unsigned const num = 7;
	colorRGBA const colors[num] = {WHITE, BROWN, LT_BROWN, DK_BROWN, OLIVE, colorRGBA(0.6, 0.25, 0.05), colorRGBA(0.6, 0.1, 0.05)};
	return colors[rgen.rand() % num];
}
colorRGBA get_stain_color(rand_gen_t &rgen, bool is_food=0) {
	if (is_food) return get_liquid_food_color(rgen);
	colorRGBA color(BLACK); // color.B = 0.0
	color.R = rgen.rand_uniform(0.0, 0.5);
	color.G = rgen.rand_uniform(0.0, 0.5);
	return color;
}

void building_t::add_stains_to_room(rand_gen_t rgen, room_t const &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	assert(has_room_geom());
	bool const backrooms(room.is_backrooms()), parking_garage(room.is_parking());
	unsigned const max_stains((backrooms ? 20 : (parking_garage ? 5 : 2))); // 2 for regular rooms, 20 for backrooms, and 5 for parking garages
	unsigned const num_floor_stains(rgen.rand() % (max_stains+1));
	unsigned const num_wall_stains((backrooms || parking_garage) ? 0 : (rgen.rand() % (2*max_stains+1))); // no backrooms or parking garage wall stains - no interior walls
	if (num_floor_stains == 0 && num_wall_stains == 0) return;
	float const window_vspacing(get_window_vspace()), height(1.5*get_flooring_thick()), rmax(0.2*window_vspacing);
	cube_t const place_area(get_walkable_room_bounds(room));
	float const place_area_xymin(min(place_area.dx(), place_area.dy()));
	if (rmax > 0.25*place_area_xymin) return; // room is too small
	// stains on the floor
	add_floor_stains(rgen, place_area, zval, room_id, tot_light_amt, objs_start, num_floor_stains, rmax);

	// black mold stains on the ceiling if wood or tile
	if (!room.is_ext_basement() && !has_parking_garage && (!is_house || has_basement_pipes)) {
		float const bot_zval(zval + get_floor_ceil_gap() - height), ceil_rmax(min(0.5f*window_vspacing, 0.4f*place_area_xymin)); // larger radius
		unsigned const num_ceil_stains(rgen.rand() % (max_stains+1));

		for (unsigned n = 0; n < num_ceil_stains; ++n) {
			float const radius(ceil_rmax*rgen.rand_uniform(0.5, 1.0));
			point const pos(gen_xy_pos_in_area(place_area, radius, rgen, bot_zval));
			cube_t const c(get_cube_height_radius(pos, radius, height));
			if (is_obj_placement_blocked(c, room, 0)) continue; // for now, just make one random attempt; okay if overlaps a ceiling light or other object
			interior->room_geom->decal_manager.add_blood_or_stain(pos, radius, BLACK, 0, 2, 0); // is_blood=0; -z
		}
	}
	// stains on the walls
	if (num_wall_stains == 0) return;
	float const fc_gap(get_floor_ceil_gap()), wall_thickness(get_wall_thickness());
	if (rmax > 0.3*fc_gap) return; // room is not tall enough (should not happen)
	vect_door_stack_t const &doorways(get_doorways_for_room(room, zval));

	for (unsigned n = 0; n < num_wall_stains; ++n) {
		bool const dim(rgen.rand_bool()), dir(rgen.rand_bool());
		if (classify_room_wall(room, zval, dim, dir, 0) == ROOM_WALL_EXT) continue; // stains don't blend against exterior walls
		float const radius(rmax*rgen.rand_uniform(0.5, 1.0)), min_wall_spacing(1.2*radius);
		point pos;
		pos[ dim] = place_area.d[dim][dir] + (dir ? -1.0 : 1.0)*height;
		pos[!dim] = rgen.rand_uniform((place_area.d[!dim][0] + min_wall_spacing), (place_area.d[!dim][1] - min_wall_spacing));
		pos.z     = rgen.rand_uniform(zval+min_wall_spacing, zval+0.75*fc_gap-min_wall_spacing); // not too high
		cube_t c; c.set_from_sphere(pos, radius);
		c.d[dim][ dir] = place_area.d[dim][dir];
		c.d[dim][!dir] = pos[dim];
		c.expand_in_dim(dim, wall_thickness); // required to intersect doors
		if (overlaps_other_room_obj(c, objs_start, 1))     continue; // check for things like closets; check_all=1 to include blinds
		if (interior->is_blocked_by_stairs_or_elevator(c)) continue; // check stairs and elevators
		if (check_if_near_missing_wall(c, room))           continue;
		bool bad_place(0);

		for (auto const &d : doorways) {
			if (d.get_true_bcube().intersects(c)) {bad_place = 1; break;}
		}
		if (bad_place) continue;
		interior->room_geom->decal_manager.add_blood_or_stain(pos, radius, get_stain_color(rgen), 0, dim, !dir); // is_blood=0
	} // for n
}
void building_t::add_floor_stains(rand_gen_t &rgen, cube_t const &place_area, float zval, unsigned room_id,
	float tot_light_amt, unsigned objs_start, unsigned num, float rmax, bool is_food)
{
	float const height(1.5*get_flooring_thick());

	for (unsigned n = 0; n < num; ++n) {
		float const radius(rmax*rgen.rand_uniform(0.5, 1.0));
		point const pos(gen_xy_pos_in_area(place_area, radius, rgen, zval));
		cube_t const c(get_cube_height_radius(pos, radius, height));
		if (overlaps_other_room_obj(c, objs_start) || is_obj_placement_blocked(c, place_area, 0)) continue; // for now, just make one random attempt
		colorRGBA const color(get_stain_color(rgen, is_food));
		interior->room_geom->decal_manager.add_blood_or_stain(point(pos.x, pos.y, zval+height), radius, color, 0, 2, 1); // is_blood=0; +z
	} // for n
}

// drawing

bool paint_draw_t::have_any_sp() const {
	for (unsigned i = 0; i <= NUM_SP_EMISSIVE_COLORS; ++i) {
		if (!sp_qbd[i].empty()) return 1;
	}
	return 0;
}
quad_batch_draw &paint_draw_t::get_paint_qbd(bool is_marker, bool is_bullet, unsigned emissive_color_id) {
	if (is_marker) return marker_qbd;
	if (is_bullet) return bullet_qbd;
	return sp_qbd[(emissive_color_id == 0) ? 0 : (1 + ((emissive_color_id-1)%NUM_SP_EMISSIVE_COLORS))]; // choose spraypaint emissive color
}
void paint_draw_t::draw_paint(shader_t &s) const { // and markers and bullet holes
	bool const have_sp(have_any_sp());
	if (!have_sp && marker_qbd.empty() && bullet_qbd.empty()) return; // nothing to do
	glDepthMask(GL_FALSE); // disable depth write
	enable_blend();
	bind_default_flat_normal_map(); // no normal map

	if (have_sp) {
		select_texture(BLUR_CENT_TEX); // spraypaint - smooth alpha blended edges

		for (unsigned i = 0; i <= NUM_SP_EMISSIVE_COLORS; ++i) {
			quad_batch_draw const &qbd(sp_qbd[i]);
			if (qbd.empty()) continue;
			if (i > 0) {s.set_color_e(sp_emissive_colors[i-1]);}
			qbd.draw();
			if (i > 0) {s.clear_color_e();}
		} // for i
	}
	if (!marker_qbd.empty()) {
		select_texture(get_texture_by_name("circle.png", 0, 0, 1, 0.0, 1, 1, 1)); // markers - sharp edges, used as alpha mask with white background color
		marker_qbd.draw();
	}
	if (!bullet_qbd.empty()) { // Note: not using parallax mapping as in draw_cracks_and_decals() because it doesn't work with TT buildings
		select_texture(BULLET_D_TEX);
		select_texture_nmap(BULLET_N_TEX); // apply normal map
		s.add_uniform_float("bump_tb_scale", -1.0); // invert the coordinate system (something backwards?)
		bullet_qbd.draw();
		s.add_uniform_float("bump_tb_scale", 1.0); // restore
		bind_default_flat_normal_map(); // no normal map
	}
	disable_blend();
	glDepthMask(GL_TRUE);
}
void paint_draw_t::clear() {
	for (unsigned i = 0; i <= NUM_SP_EMISSIVE_COLORS; ++i) {sp_qbd[i].clear();}
	marker_qbd.clear();
	bullet_qbd.clear();
}

void building_decal_manager_t::commit_pend_tape_qbd() {
	pend_tape_qbd.add_quads(tape_qbd);
	pend_tape_qbd.clear();
}
void building_decal_manager_t::add_burn_spot(point const &pos, float radius) {
	// if there are too many existing spots, remove the first (oldest) one; this can be slow, but shouldn't happen very often
	unsigned const max_spots = 100;
	unsigned const num_spots(burn_qbd.verts.size()/6); // 6 verts/2 triangles per quad
	if (num_spots >= max_spots) {burn_qbd.verts.erase(burn_qbd.verts.begin(), (burn_qbd.verts.begin() + 6*(num_spots - max_spots + 1)));}
	burn_qbd.add_quad_dirs(pos, -plus_x*radius, plus_y*radius, BLACK); // -x!
}
void building_decal_manager_t::add_blood_or_stain(point const &pos, float radius, colorRGBA const &color, bool is_blood, unsigned dim, bool dir) {
	assert(dim <= 2);
	tex_range_t tex_range(tex_range_t::from_atlas((rgen.rand()&1), (rgen.rand()&1), 2, 2)); // 2x2 texture atlas
	tex_range.swap_xy = rgen.rand_bool();
	vector3d ds, dt, dn(vector_from_dim_dir(dim, dir));
	ds[(dim+1)%3] = -1.0;
	dt[(dim+2)%3] =  1.0;
	if (!dir) {swap(ds, dt);} // use correct winding order
	blood_qbd[!is_blood].add_quad_dirs(pos, ds*radius, dt*radius, color, dn, tex_range); // -x!
}
void building_decal_manager_t::remove_blood_or_stain(cube_t const &rem_area, bool is_blood) {
	// we're not tracking indices in add_blood_or_stain(), so we must iterate, and set all vertices to the same value to remove a stain
	auto &verts(blood_qbd[!is_blood].verts);
	assert((verts.size() % 6) == 0); // each quad is 2 tris = 6 verts

	for (unsigned i = 0; i < verts.size(); i += 6) { // iterate by quad
		if (!rem_area.contains_pt(verts[i].v)) continue; // not this decal
		for (unsigned n = 1; n < 6; ++n) {verts[i+n] = verts[i];} // shrink quad to zero area
	}
}
void building_decal_manager_t::draw_building_interior_decals(shader_t &s, bool player_in_building, bool shadow_only) const {
	if (shadow_only) { // shadow pass, draw tape only
		if (player_in_building) {
			tape_qbd.draw(); // somewhat inefficient, since we have to send all the data for every light source
			pend_tape_qbd.draw();
		}
		return;
	}
	paint_draw[1].draw_paint(s); // draw exterior paint always - this will show up on windows (even when looking outside into another part of the same building)
	if (!player_in_building) return;
	paint_draw[0].draw_paint(s); // draw interior paint

	if (!tp_qbd.empty()) { // toilet paper squares: double sided, lit from top
		glDisable(GL_CULL_FACE); // draw both sides
		select_no_texture();
		select_texture_nmap(get_toilet_paper_nm_id()); // apply normal map
		tp_qbd.draw(); // use a VBO for this if the player leaves the building and then comes back?
		bind_default_flat_normal_map(); // no normal map
		glEnable(GL_CULL_FACE);
	}
	if (!tape_qbd.empty() || !pend_tape_qbd.empty()) { // tape lines: single sided so that lighting works, both sides drawn independently
		select_no_texture();
		tape_qbd.draw();
		pend_tape_qbd.draw();
	}
	bool const draw_graffiti(player_in_basement >= 2 && !graffiti_qbd.empty());

	if (!blood_qbd[0].empty() || !blood_qbd[1].empty() || !glass_qbd.empty() || !burn_qbd.empty() || draw_graffiti) { // draw alpha blended decals
		glDepthMask(GL_FALSE); // disable depth write
		enable_blend();

		for (unsigned i = 0; i < 2; ++i) {
			if (blood_qbd[i].empty()) continue;
			select_texture(i ? get_texture_by_name("atlas/blood_white.png") : BLOOD_SPLAT_TEX);
			blood_qbd[i].draw();
		}
		if (!glass_qbd.empty()) {
			select_texture(get_texture_by_name("interiors/broken_glass.png"));
			glass_qbd.draw();
		}
		if (!burn_qbd.empty() || draw_graffiti) {
			select_texture(BLUR_CENT_TEX);
			burn_qbd.draw();
			
			if (draw_graffiti) {
				s.add_uniform_float("bump_map_mag", 0.0); // no normal maps; must set because texture coords result in zero derivatives
				graffiti_qbd.draw();
				s.add_uniform_float("bump_map_mag", 1.0);
			}
		}
		disable_blend();
		glDepthMask(GL_TRUE);
	}
	if (!crack_qbd.empty()) { // draw cracks; must enable depth testing so that this works with exterior walls/windows
		glDisable(GL_CULL_FACE); // draw both sides
		select_no_texture(); // or a blur?
		crack_qbd.draw();
		glEnable(GL_CULL_FACE);
	}
}


