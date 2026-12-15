// 3D World - Police Station Buildings
// by Frank Gennari 11/28/26

#include "function_registry.h"
#include "buildings.h"
#include "city_model.h"

//extern object_model_loader_t building_obj_model_loader;

struct room_cand_t {
	unsigned rid, num_floors, floor_mask; // floor mask only includes the first 8 floors
	bool used=0;
	room_cand_t(unsigned r, unsigned n, unsigned f) : rid(r), num_floors(n), floor_mask(f) {}
};

void building_t::assign_police_station_rooms(rand_gen_t rgen) {
	assert(interior);
	// find all rooms that could be interrogation rooms, jail cells, or holding cells
	float const floor_spacing(get_window_vspace()), wall_thick(get_wall_thickness()), wall_hthick(0.5*wall_thick);
	float const door_width(get_doorway_width()), fc_gap(get_floor_ceil_gap());
	vector<room_cand_t> cand_rooms;

	for (unsigned r = 0; r < interior->rooms.size(); ++r) {
		room_t &room(get_room(r));
		if (room.is_ext_basement()) continue; // leave these for jail cells

		if (!is_private_single_ent_room(r)) {
			if (room.z1() >= ground_floor_z1 && !room.is_hallway && !room.has_stairs && !room.has_elevator && !room.is_sec_bldg) {room.is_office = 1;} // maybe make an office
			continue;
		}
		unsigned const num_floors(round_fp(room.dz()/floor_spacing));
		unsigned floor_mask(0);

		for (unsigned f = 0; f < num_floors; ++f) {
			if (is_private_single_ent_room_on_floor(r, f)) {floor_mask |= (1U << f);}
		}
		cand_rooms.emplace_back(r, num_floors, floor_mask);
	} // for r
	// save extb walls stat so that they're properly ordered
	vect_cube_t extb_walls[2];

	for (unsigned d = 0; d < 2; ++d) {
		unsigned const ix(interior->extb_walls_start[d]);
		vect_cube_t &walls(interior->walls[d]);
		assert(ix <= walls.size());
		extb_walls[d].insert(extb_walls[d].end(), walls.begin()+ix, walls.end());
		walls.resize(ix); // remove ext walls
	}
	// find adjacent cand rooms that aren't connected to make into {interrogation, viewing} room pairs; stop if there are fewer than 3 cands (int room pair + bathroom)
	unsigned num_cand_rem(cand_rooms.size()), num_int_rooms(0), num_cells[2] = {};
	bool need_security_room(0);

	for (auto r1 = cand_rooms.begin(); r1 != cand_rooms.end() && num_cand_rem >= 3 && num_int_rooms < 3; ++r1) {
		if (r1->used) continue; // already assigned
		room_t &room1(get_room(r1->rid));
		cube_t r1_exp(room1);
		r1_exp.expand_by_xy(wall_thick);
		unsigned exclude_room(r1->rid);

		for (door_stack_t const &ds : interior->door_stacks) { // rooms must not be connected with a door
			if (ds.is_connected_to_room(r1->rid)) {exclude_room = ds.get_conn_room(r1->rid); break;}
		}
		for (auto r2 = r1+1; r2 != cand_rooms.end(); ++r2) { // check rooms after r1
			if (r2->used)                 continue; // already assigned
			if (r2->rid == exclude_room)  continue; // directly connects to r1; shouldn't happen unless there are only 2 rooms due to single door constraint
			unsigned const floor_mask(r1->floor_mask & r2->floor_mask); // floors shared by both rooms
			if (floor_mask == 0)          continue; // no shared floors
			room_t &room2(get_room(r2->rid));
			if (room2.z1() != room1.z1()) continue; // not same level
			cube_t r2_exp(room2);
			r2_exp.expand_by_xy(wall_thick);
			if (!r2_exp.intersects_xy(r1_exp)) continue; // not adjacent
			cube_t shared_area(r1_exp);
			shared_area.intersect_with_cube(r2_exp);
			bool const dim(shared_area.dy() < shared_area.dx()); // wall dim separating rooms
			if (shared_area.get_sz_dim(!dim) < 4.0*wall_thick + 1.5*door_width) continue; // wall too short
			bool const r1_interr(room1.get_area_xy() > room2.get_area_xy()); // interrogation room is larger than viewing room
			bool const dir(r1_interr ^ (room1.get_center_dim(dim) < room2.get_center_dim(dim)));
			cube_t wall(shared_area);
			set_wall_width(wall, shared_area.get_center_dim(dim), wall_hthick, dim); // set thickness
			wall.expand_in_dim(!dim, -wall_thick); // shrink off overlapping ends
			assert(r1->num_floors == r2->num_floors);

			for (unsigned f = 0; f < r1->num_floors; ++f) {
				wall.z1() = shared_area.z1() + f*floor_spacing;
				wall.z2() = wall       .z1() +   floor_spacing;

				if (!(floor_mask & (1U << f))) {
					interior->walls[dim].push_back(wall); // add wall section just for this floor
					continue;
				}
				room1.assign_to((r1_interr ? RTYPE_INTERR  : RTYPE_VIEWING), f);
				room2.assign_to((r1_interr ? RTYPE_VIEWING : RTYPE_INTERR ), f);
				add_one_way_mirror_to_wall(wall, dim, dir, (r1_interr ? r1->rid : r2->rid), (r1_interr ? r2->rid : r1->rid));
				need_security_room = 1;
			} // for f
			r1->used = r2->used = 1;
			num_cand_rem -= 2;
			++num_int_rooms;
			break; // only need one pair for r1
		} // for r2
	} // for r1
	// any remaining private rooms can be made into jail cells or holding cells, with possibly a security room
	for (room_cand_t &c : cand_rooms) {
		if (num_cand_rem <= 1) break; // reserve one cand for the bathroom
		if (c.used) continue; // interrogation or viewing room from above
		room_t &room(get_room(c.rid));
		bool const is_holding(room.get_area_xy() > 4.0*floor_spacing*floor_spacing); // larger rooms are holding cells
		if (room.z1() >= ground_floor_z1 && num_cells[is_holding]++ >= 3) continue; // already have 3 rooms of this type; basements don't count

		for (unsigned f = 0; f < c.num_floors; ++f) {
			if (!(c.floor_mask & (1U << f))) continue;
			room_type rtype(is_holding ? RTYPE_HOLD_CELL : RTYPE_JAIL_CELL);

			if (f == 0 && !is_holding && need_security_room) { // make first ground floor holding cell into a security room
				rtype = RTYPE_SECURITY;
				need_security_room = 0;
				c.floor_mask &= ~(1U << f); // no metal doors or bars
			}
			room.assign_to(rtype, f);
		}
		change_room_door_type(c.rid, (is_holding ? DOOR_TYPE_BARS : DOOR_TYPE_JAIL), c.floor_mask); // replace office door with metal door

		if (is_holding) { // remove wall section and replace with bars
			bool dim(0), dir(0);
			if (!get_room_doorway_dim_dir(room, room.zc(), dim, dir, 1)) {assert(0);} // all_floors=1
			bool const in_basement(room.z1() < ground_floor_z1);
			cube_t const &part(parts[room.part_id]);
			cube_t wall_sub(get_room_wall_bounds(room));
			set_wall_width(wall_sub, room.d[dim][dir], 1.5*wall_thick, dim); // shrink to one wall with some padding to pick up full wall on either side of room
			if (!in_basement || wall_sub.d[!dim][0] > part.d[!dim][0] + wall_hthick) {wall_sub.d[!dim][0] += wall_hthick;} // add edge strip if not at part/ext wall boundary
			if (!in_basement || wall_sub.d[!dim][1] < part.d[!dim][1] - wall_hthick) {wall_sub.d[!dim][1] -= wall_hthick;} // add edge strip if not at part/ext wall boundary
			vect_cube_t &walls(interior->walls[dim]);
			vect_cube_t walls_clipped; // has gap for the door
			interior->open_walls.push_back(wall_sub);

			for (cube_t const &w : walls) {
				if (!w.intersects(wall_sub)) continue;
				walls_clipped.push_back(w);
				walls_clipped.back().intersect_with_cube_xy(wall_sub);
			}
			assert(walls_clipped.size() == 2);
			subtract_cube_from_cubes(wall_sub, walls);
			bool is_mixed_stack(0);

			for (unsigned f = 0; f < c.num_floors; ++f) { // add walls for skipped floors back in
				if (c.floor_mask & (1U << f)) continue; // this floor stays open

				for (cube_t &w : walls_clipped) {
					w.z1() = room.z1() + f*floor_spacing;
					w.z2() = w   .z1() +   floor_spacing;
					walls.push_back(w);
				}
				is_mixed_stack = 1;
			} // for f
			// find the connected room and mark that as having an open wall as well
			cube_t test_cube(wall_sub);
			test_cube.expand_in_dim(dim, 2.0*wall_thick);
			unsigned num_adj_rooms(0);

			for (room_t &r : interior->rooms) {
				if (!r.intersects_no_adj(test_cube)) continue;
				r.mark_open_wall(dim, (dir ^ (r != room))); // maybe not on all floors, but okay
				++num_adj_rooms;
			}
			if (num_adj_rooms > 2) { // find interior walls splitting this room and add edges to them; bottom trim has small gaps though
				for (cube_t const &wall : interior->walls[!dim]) {
					if (!wall.intersects(test_cube)) continue;
					cube_t new_seg(wall);
					new_seg.intersect_with_cube(test_cube);
					walls.push_back(new_seg);
				}
			}
			// make doors open outward with correct conn dir for textures to match the bars, and expand doors to full height
			for (door_stack_t &ds : interior->door_stacks) {
				if (!ds.is_connected_to_room(c.rid)) continue;
				interior->set_door_stack_open_dir(ds, dir);
				bool const do_swap(ds.conn_room[0] != c.rid); // make first room the inside cell so that bar textures match
				
				for (unsigned dix = ds.first_door_ix; dix < interior->doors.size(); ++dix) {
					door_t &door(interior->doors[dix]);
					if (!ds.is_same_stack(door)) break; // moved to a different stack, done
					if (do_swap) {swap(door.conn_room[0], door.conn_room[1]);}
					door.z2() = door.z1() + fc_gap; // expand to full height (no gap at top)
				} // for dix
				if (do_swap) {swap(ds.conn_room[0], ds.conn_room[1]);}
				ds.split_type = is_mixed_stack;
			} // for ds
		}
		else { // cell; make sure metal door opens outward; okay to change for floors that aren't cells
			for (door_stack_t &ds : interior->door_stacks) {
				if (!ds.is_connected_to_room(c.rid)) continue;
				bool const open_dir(room.get_center_dim(ds.dim) < ds.get_center_dim(ds.dim));
				interior->set_door_stack_open_dir(ds, open_dir);
			}
		}
		--num_cand_rem;
	} // for c
	for (unsigned d = 0; d < 2; ++d) { // restore extb walls
		interior->extb_walls_start[d] = interior->walls[d].size();
		vector_add_to(extb_walls[d], interior->walls[d]);
	}
}

bool building_t::is_private_single_ent_room(unsigned room_id) const {
	room_t const &room(get_room(room_id));
	if (room.has_elevator || room.is_hallway || room.is_sec_bldg || room.open_wall_mask || room.has_stairs == 255) return 0;
	if (has_parking_garage && room.part_id == (uint8_t)basement_part_ix) return 0; // skip parking garage
	if (count_num_int_doors(room) > 1) return 0;
	if (has_bcube_int_no_adj(room, interior->wall_clip_cubes)) return 0; // may not need to test; doesn't consider floor
	return 1;
}
bool building_t::is_private_single_ent_room_on_floor(unsigned room_id, unsigned floor_ix) const {
	room_t const &room(get_room(room_id));
	if (room.has_stairs_on_floor(floor_ix)) return 0;

	if (maybe_has_ext_door_this_floor(room.z1(), floor_ix)) {
		float const zval(room.z1() + floor_ix*get_window_vspace());
		if (is_room_adjacent_to_ext_door(room, zval)) return 0;
	}
	return 1;
}

void building_interior_t::set_door_stack_open_dir(door_stack_t &ds, bool open_dir) {
	if (ds.open_dir == open_dir) return; // already correct
	ds.open_dir = open_dir;
	// swap hinge side if swapping open dir causes this door to intersect another door
	cube_t const open_bcube(ds.get_open_door_path_bcube());
	bool swap_hinge_side(0);

	for (door_stack_t &ds2 : door_stacks) {
		if (ds2 == ds) continue; // skip self
		if (ds2.get_open_door_path_bcube().intersects_no_adj(open_bcube)) {swap_hinge_side = 1; break;}
	}
	ds.hinge_side ^= swap_hinge_side;

	for (unsigned dix = ds.first_door_ix; dix < doors.size(); ++dix) {
		door_t &door(doors[dix]);
		if (!ds.is_same_stack(door)) break; // moved to a different stack, done
		door.open_dir    = open_dir;
		door.hinge_side ^= swap_hinge_side;
	}
}

void building_t::change_room_door_type(unsigned room_id, unsigned door_type, unsigned floor_mask) {
	float const floor_spacing(get_window_vspace());
	room_t const &room(get_room(room_id));

	for (door_stack_t &ds : interior->door_stacks) { // rooms must not be connected with a door
		if (!ds.is_connected_to_room(room_id)) continue;
		ds.type = door_type;

		for (unsigned dix = ds.first_door_ix; dix < interior->doors.size(); ++dix) {
			door_t &door(interior->doors[dix]);
			if (!ds.is_same_stack(door)) break; // moved to a different stack, done
			if (!(floor_mask & (1U << room.get_floor_containing_zval(door.zc(), floor_spacing)))) continue;
			door.type = door_type;
		}
	} // for ds
}

// room_id1 is mirrored side, room_id2 is transparent side; dir is viewing dir through back of mirror
void building_t::add_one_way_mirror_to_wall(cube_t const &wall, bool dim, bool dir, unsigned room_id1, unsigned room_id2) {
	float const floor_spacing(get_window_vspace()), fc_thick(get_fc_thickness()), window_height(0.6*floor_spacing);
	float const wall_len(wall.get_sz_dim(!dim)), window_width(min(0.8*wall_len, max(0.33*wall_len, 0.75*floor_spacing)));
	cube_t window(wall);
	window.z2() = wall.z2() - fc_thick; // up to the ceiling
	window.z1() = window.z2() - window_height;
	set_wall_width(window, wall.get_center_dim(!dim), 0.5*window_width, !dim);
	window.expand_in_dim(dim, -0.3*wall.get_sz_dim(dim)); // narrower than wall
	interior->int_windows.emplace_back(window, room_id1);
	get_room(room_id1).set_interior_window();
	get_room(room_id2).set_interior_window(); // is this needed even if we can't look inside?
	// remove the wall section
	cube_t wall_sub(window);
	wall_sub.expand_in_dim(dim, wall.get_sz_dim(dim)); // make sure it cuts the entire wall thickness
	vect_cube_t &walls(interior->walls[dim]);
	subtract_cube_from_cubes(wall_sub, walls);
}

bool building_t::get_room_doorway_dim_dir(cube_t const &room, float zval, bool &dim, bool &dir, bool all_floors) const {
	vect_door_stack_t const &doorways(get_doorways_for_room(room, zval, all_floors));
	if (doorways.empty()) return 0; // error?
	dim = doorways.front().dim; // choose first doorway
	dir = (room.get_center_dim(dim) < doorways.front().get_center_dim(dim));
	return 1;
}

void building_t::add_police_jail_cell_objs(rand_gen_t rgen, room_t const &room, float &zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	bool dim(0), dir(0);
	if (!get_room_doorway_dim_dir(room, zval, dim, dir)) {assert(0);}
	bool const sink_on_back_wall(zval < ground_floor_z1 /*&& !room.is_ext_basement()*/); // in basement, where it won't block a window
	bool const bed_side(rgen.rand_bool());
	float const wall_hthick(0.5*get_wall_thickness()), bars_depth_pos(room.d[dim][dir] - (dir ? 1.0 : -1.0)*wall_hthick), bars_hthick(0.4*wall_hthick);
	zval = add_flooring(room, zval, room_id, tot_light_amt, FLOORING_LGTILE);
	cube_t cell(get_room_bounds(room));
	set_cube_zvals(cell, zval, zval+get_floor_ceil_gap());
	cube_t place_area(cell);
	place_area.expand_by_xy(-2.0*get_trim_thickness()); // add extra padding for window bars
	populate_jail_cell(rgen, cell, place_area, zval, room_id, tot_light_amt, !dim, !dir, bed_side, sink_on_back_wall, bars_hthick, bars_depth_pos);
}

void building_t::add_holding_cell_objs(rand_gen_t rgen, room_t const &room, float &zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	// add benches along the walls
	float const floor_spacing(get_window_vspace()), max_len(min(1.0*floor_spacing, 0.8*min(room.dx(), room.dy()))), bench_height(0.22*floor_spacing);
	zval = add_flooring(room, zval, room_id, tot_light_amt, FLOORING_LGTILE);
	vector3d const bench_sz(rgen.rand_uniform(0.7, 0.9), rgen.rand_uniform(0.8, 1.0)*max_len/bench_height, 1.0); // D, W, H
	unsigned const num_benches((rgen.rand() % 5) + 4); // 4-8
	cube_t bench_area(get_room_wall_bounds(room));
	bench_area.expand_by_xy(-0.25*get_wall_thickness()); // add more of a gap between walls

	for (unsigned n = 0; n < num_benches; ++n) {
		if (!place_obj_along_wall(TYPE_BENCH, room, bench_height, bench_sz, rgen, zval, room_id, tot_light_amt, bench_area, objs_start, 1.0, 1)) break;
	}
}

void building_t::add_police_interr_room_objs(rand_gen_t rgen, room_t &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	float const floor_spacing(get_window_vspace()), wall_thick(get_wall_thickness());
	cube_t const room_bounds(get_room_wall_bounds(room));
	vect_room_object_t &objs(interior->room_geom->objs);
	point const place_pos(room.xc(), room.yc(), zval);
	vect_cube_t blockers;
	add_table_and_chairs(rgen, room, blockers, room_id, place_pos, WHITE, 0.0, tot_light_amt, 2, 0, 3, 0, 0, 1); // metal table with 2 chairs

	// add the mirror
	for (cube_with_ix_t const &w : interior->int_windows) {
		if (w.ix != room_id || w.z2() < zval || w.z1() > (zval + floor_spacing)) continue; // wrong room or floor
		bool const dim(w.dy() < w.dx()), dir(room.get_center_dim(dim) < w.get_center_dim(dim));
		float const wall_edge(room_bounds.d[dim][dir]);
		cube_t mirror(w);
		mirror.d[dim][ dir] = wall_edge;
		mirror.d[dim][!dir] = wall_edge - (dir ? 1.0 : -1.0)*0.25*wall_thick;
		// flag RO_FLAG_IN_MALL + get_trim_color() to give it a frame?
		objs.emplace_back(mirror, TYPE_MIRROR, room_id, dim, !dir, (RO_FLAG_NOCOLL | RO_FLAG_IN_JAIL), tot_light_amt, SHAPE_CUBE);
		room.set_has_mirror();
		// add wall below the mirror
		cube_t wall(w);
		set_wall_width(wall, w.get_center_dim(dim), 0.5*wall_thick, dim);
		set_cube_zvals(wall, zval, w.z1());
		add_short_wall_with_trim(wall, dim, room_id, 1.0);
		break; // there should be only one
	} // for w
	// add camera in the corner across from the doorway
	bool dim(0), dir(0);

	if (get_room_doorway_dim_dir(room, zval, dim, dir)) { // should always be true
		float const ceil_zval(zval + get_floor_ceil_gap());
		float const length(0.09*floor_spacing), width(0.4*length), height(0.5*length);
		float const wall_pos(room_bounds.d[dim][!dir]), signed_len((dir ? 1.0 : -1.0)*length);
		cube_t camera;
		set_cube_zvals(camera, (ceil_zval - height), ceil_zval);
		set_wall_width(camera, room.get_center_dim(!dim), 0.5*width, !dim);
		camera.d[dim][!dir] = wall_pos + 0.25*signed_len; // near the wall
		camera.d[dim][ dir] = wall_pos + 1.25*signed_len; // extend away from the wall
		objs.emplace_back(camera, TYPE_CAMERA, room_id, dim, dir, (RO_FLAG_NOCOLL | RO_FLAG_ADJ_LO), tot_light_amt, SHAPE_CUBE, WHITE);
	}
}

void building_t::add_police_viewing_room_objs(rand_gen_t rgen, room_t const &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	point const place_pos(room.xc(), room.yc(), zval);
	vect_room_object_t &objs(interior->room_geom->objs);
	unsigned const table_ix(objs.size());
	vect_cube_t blockers;
	
	if (add_table_and_chairs(rgen, room, blockers, room_id, place_pos, WHITE, 0.0, tot_light_amt, 2, 0, 1, 0, 0, 1) > 0) { // plastic table with 2 chairs
		// add a phone on the table
		room_object_t const &table(objs[table_ix]);
		assert(table.type == TYPE_TABLE);
		if (place_phone_on_obj(rgen, table, room_id, tot_light_amt, rgen.rand_bool(), rgen.rand_bool())) {objs[table_ix].flags |= RO_FLAG_ADJ_TOP;}
	}
}
