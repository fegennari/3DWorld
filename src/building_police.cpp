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
	float const floor_spacing(get_window_vspace()), wall_thick(get_wall_thickness()), door_width(get_doorway_width());
	vector<room_cand_t> cand_rooms;

	for (unsigned r = 0; r < interior->rooms.size(); ++r) {
		if (!is_private_single_ent_room(r)) continue;
		room_t const &room(get_room(r));
		unsigned const num_floors(round_fp(room.dz()/floor_spacing));
		unsigned floor_mask(0);

		for (unsigned f = 0; f < num_floors; ++f) {
			if (is_private_single_ent_room_on_floor(r, f)) {floor_mask |= (1U << f);}
		}
		cand_rooms.emplace_back(r, num_floors, floor_mask);
	} // for r
	unsigned num_cand_rem(cand_rooms.size());
	unsigned num_cells[2] = {};

	// find adjacent cand rooms that aren't connected to make into {interrogation, viewing} room pairs; stop if there are fewer than 3 cands (int room pair + bathroom)
	for (auto r1 = cand_rooms.begin(); r1 != cand_rooms.end() && num_cand_rem >= 3; ++r1) {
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
			if (num_cells[r1_interr]++ >= 3) continue; // already have 3 rooms of this type
			bool const dir(r1_interr ^ (room1.get_center_dim(dim) < room2.get_center_dim(dim)));
			assert(r1->num_floors == r2->num_floors);

			for (unsigned f = 0; f < r1->num_floors; ++f) {
				if (!(floor_mask & (1U << f))) continue;
				room1.assign_to((r1_interr ? RTYPE_INTERR  : RTYPE_VIEWING), f);
				room2.assign_to((r1_interr ? RTYPE_VIEWING : RTYPE_INTERR ), f);
				cube_t wall(shared_area);
				wall.z1() += f*floor_spacing;
				wall.z2()  = wall.z1() + floor_spacing;
				set_wall_width(wall, shared_area.get_center_dim(dim), 0.5*wall_thick, dim); // set thickness
				wall.expand_in_dim(!dim, -0.5*wall_thick); // shrink off overlapping ends
				add_one_way_mirror_to_wall(wall, dim, dir);
			} // for f
			r1->used = r2->used = 1;
			num_cand_rem -= 2;
			break; // only need one pair for r1
		} // for r2
	} // for r1
	//cout << TXT(interior->rooms.size()) << TXT(cand_rooms.size()) << TXT(num_cand_rem) << endl; // TESTING

	// any remaining private rooms can be made into jail cells or holding cells
	for (room_cand_t const &c : cand_rooms) {
		if (num_cand_rem <= 1) break; // reserve one cand for the bathroom
		if (c.used) continue; // interrogation or viewing room from above
		room_t &room(get_room(c.rid));
		bool const is_holding(room.get_area_xy() > 4.0*floor_spacing*floor_spacing); // larger rooms are holding cells

		for (unsigned f = 0; f < c.num_floors; ++f) {
			if (!(c.floor_mask & (1U << f))) continue;
			room.assign_to((is_holding ? RTYPE_HOLD_CELL : RTYPE_JAIL_CELL), f);
		}
		// replace office door with metal door
		unsigned const door_type(is_holding ? DOOR_TYPE_BARS : DOOR_TYPE_JAIL);

		for (door_stack_t &ds : interior->door_stacks) { // rooms must not be connected with a door
			if (!ds.is_connected_to_room(c.rid)) continue;
			ds.type = door_type;

			for (unsigned dix = ds.first_door_ix; dix < interior->doors.size(); ++dix) {
				door_t &door(interior->doors[dix]);
				if (!ds.is_same_stack(door)) break; // moved to a different stack, done
				door.type = door_type;
			}
		} // for ds
		if (is_holding) { // remove wall section and replace with bars
			//mark_open_wall()
		}
		--num_cand_rem;
	} // for c
}

bool building_t::is_private_single_ent_room(unsigned room_id) const {
	room_t const &room(get_room(room_id));
	if (room.has_elevator || room.is_hallway || room.is_sec_bldg || room.open_wall_mask || room.has_stairs == 255) return 0;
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

void building_t::add_one_way_mirror_to_wall(cube_t const &wall, bool dim, bool dir) {
	// TODO: interior window + mirror
}

void building_t::add_police_jail_cell_objs(rand_gen_t rgen, room_t const &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	// TODO
	//populate_jail_cell(rgen, cell, place_area, zval, room_id, tot_light_amt, !dim, dir, bed_side, sink_on_back_wall, is_lit, bars_hthick, bars_depth_pos);
}

void building_t::add_holding_cell_objs(rand_gen_t rgen, room_t const &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	// TODO: similar to add_prison_jail_cell_objs()
}

void building_t::add_police_interr_room_objs(rand_gen_t rgen, room_t const &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	// TODO: rectangular plastic table with two chairs
}

void building_t::add_police_viewing_room_objs(rand_gen_t rgen, room_t const &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start) {
	// TODO: table with chairs
}
