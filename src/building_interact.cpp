// 3D World - Building vs. Player/AI Interaction Logic
// by Frank Gennari 1/14/21

#include "3DWorld.h"
#include "function_registry.h"
#include "buildings.h"
#include "openal_wrap.h"

// physics constants, currently applied to balls
float const KICK_VELOCITY  = 0.0025;
float const MIN_VELOCITY   = 0.0001;
float const MIN_VELOCITY_SQ= MIN_VELOCITY*MIN_VELOCITY;
float const SMOKE_VELOCITY = 0.0006;
float const OBJ_DECELERATE = 0.008;
float const OBJ_GRAVITY    = 0.0003; // unsigned magnitude
float const TERM_VELOCITY  = 1.0;
float const OBJ_ELASTICITY = 0.8;

extern bool tt_fire_button_down, flashlight_on, use_last_pickup_object, city_action_key, can_do_building_action, toggle_room_light, player_wait_respawn;
extern bool building_alarm_active, player_in_mall;
extern int player_in_closet, camera_surf_collide, can_pickup_bldg_obj, building_action_key, animate2, frame_counter, player_in_elevator, player_in_attic, player_in_basement;
extern float fticks, CAMERA_RADIUS, office_chair_rot_rate, dist_to_fire_sq;
extern double tfticks, camera_zh;
extern building_dest_t cur_player_building_loc;
extern building_t const *player_building;


bool player_can_open_door(door_t const &door);
bool player_holding_lit_flashlight();
void recharge_flashlight();
unsigned player_has_room_key();
bool player_has_pool_cue();
bool was_room_stolen_from(unsigned room_id);
void register_broken_object(room_object_t const &obj);
void record_building_damage(float damage);
bool use_vending_machine(room_object_t &obj);
bool trash_held_object(room_object_t &trashcan);
void pool_ball_in_pocket(unsigned ball_number);
void refill_thirst(bool only_if_low=0);
colorRGBA get_glow_color(float stime, bool fade);
void play_hum_sound(point const &pos, float gain, float pitch);
bool ceiling_fan_is_on(room_object_t &obj, vect_room_object_t const &objs);
bool object_has_something_on_it(room_object_t const &obj, vect_room_object_t const &objs, vect_room_object_t::const_iterator objs_end);
float get_tub_water_zval(room_object_t const &c);
void set_alarm_clock(unsigned obj_id);

// Note: pos is in camera space
void gen_sound_thread_safe(unsigned id, point const &pos, float gain, float pitch, float gain_scale, bool skip_if_already_playing) {
	assert(gain > 0.0 && pitch > 0.0 && gain_scale > 0.0);
	float const dist(p2p_dist(get_camera_pos(), pos)), dscale(10.0*CAMERA_RADIUS*gain_scale); // distance at which volume is halved
	gain *= dscale/(dist + dscale);
	if (gain < 0.025) return; // too soft to hear
#pragma omp critical(gen_sound)
	gen_sound(id, pos, gain, pitch, 0, zero_vector, skip_if_already_playing);
}

// lights

float get_radius_for_room_light(room_object_t const &obj);

bool is_motion_detected(point const &activator, cube_t const &light, cube_t const &room, float fc_gap) {
	return (room.contains_pt(activator) && activator.z < light.z1() && activator.z > (light.z2() - fc_gap));
}

void building_t::run_light_motion_detect_logic(point const &camera_bs) {
	if (!animate2)             return;
	if (is_house || !interior) return; // office buildings only
	if (player_in_elevator)    return; // skip so that we don't have a lot of clicking when lights switch on due to AIs while passing floors
	float const floor_spacing(get_window_vspace()), fc_gap(get_floor_ceil_gap());
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (i->type != TYPE_LIGHT || !i->is_active() || !i->is_powered()) continue; // not a light, unpowered, or not motion activated
		assert(i->room_id < interior->rooms.size());
		room_t const &room(interior->rooms[i->room_id]);
		bool const is_player(is_motion_detected(camera_bs, *i, room, fc_gap));
		bool activated(is_player);
		float &off_time(i->light_amt); // store auto off time in the light_amt field

		for (auto p = interior->people.begin(); p != interior->people.end() && !activated; ++p) {
			if (p->is_waiting_or_stopped()) continue; // skip if stopped/waiting
			if (fabs(p->pos.z - camera_bs.z) > 0.75*floor_spacing) continue; // player is on a different floor, skip (too many clicking sounds)
			activated |= is_motion_detected(p->pos, *i, room, fc_gap);
		}
		if (activated) {
			off_time = tfticks + 10.0*TICKS_PER_SECOND; // automatically turn off 10s since last activation
			if (i->is_lit()) continue; // stays lit - no change
		}
		else {
			if (!animate2)          continue; // no auto off
			if (!i->is_lit())       continue; // already off, and stays off
			if (tfticks < off_time) continue; // already on, and not yet time to switch off
		}
		i->toggle_lit_state();
		set_obj_lit_state_to(i->room_id, i->z2(), i->is_lit());
		register_light_state_change(*i, i->get_cube_center());
		if (1 || is_player) {register_indir_lighting_state_change(i - interior->room_geom->objs.begin());} // only update for player activations?
	} // for i
}

// Note: called by the player; closest_to is in building space, not camera space
bool building_t::toggle_room_light(point const &closest_to, bool sound_from_closest_to, int room_id, bool inc_lamps, bool closet_light, bool known_in_attic) {
	if (!has_room_geom()) return 0; // error?
	// attic lights on posts are exactly between roof tquads and point_in_attic() may not return the correct value, so known_in_attic should be passed in
	bool const in_attic(known_in_attic || point_in_attic(closest_to));

	if (room_id < 0 && !in_attic) { // caller has not provided a valid room_id, so determine it now
		room_id = get_room_containing_pt(get_inv_rot_pos(closest_to));
		if (room_id < 0) return 0; // closest_to is not contained in a room of this building
	}
	bool const ignore_floor(in_attic || get_room(room_id).is_single_floor);
	vect_room_object_t &objs(interior->room_geom->objs);
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators
	bool const in_closet(closet_light || bool(player_in_closet)); // while in the closet, player can only toggle closet lights and not room lights
	float closest_dist_sq(0.0);
	int closest_light(-1);

	for (auto i = objs.begin(); i != objs_end; ++i) {
		if (!i->is_light_type() || (!inc_lamps && i->type == TYPE_LAMP)) continue; // not a light
		if ( in_attic && !i->in_attic())        continue;
		if (!in_attic && i->room_id != room_id) continue; // wrong room; can we break once we've passed the room?
		if (i->in_closet() != in_closet)        continue;
		if (i->in_elevator())                   continue; // can't toggle elevator light
		if (i->z2() < closest_to.z)             continue; // below the query pos; needed for malls
		if (!ignore_floor && get_floor_for_zval(i->z1()) != get_floor_for_zval(closest_to.z)) continue; // wrong floor (skip garages and sheds)
		point center(i->get_cube_center());
		if (is_rotated()) {do_xy_rotate(bcube.get_cube_center(), center);}
		float const dist_sq(p2p_dist_sq(closest_to, center));
		if (closest_dist_sq == 0.0 || dist_sq < closest_dist_sq) {closest_dist_sq = dist_sq; closest_light = int(i - objs.begin());}
	} // for i
	if (closest_light < 0) return 0;
	room_object_t const &light(objs[closest_light]);
	toggle_light_object(light, (sound_from_closest_to ? closest_to : light.get_cube_center()));
	return 1;
}
bool building_t::toggle_walkway_lights(point const &pos) {
	for (building_walkway_t const &w : walkways) {
		if (!w.is_owner || !w.bcube.contains_pt(pos)) continue;
		vect_room_object_t &objs(interior->room_geom->objs);
		auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators
		bool found(0);

		for (auto i = objs.begin(); i != objs_end; ++i) { // toggle all walkway lights for this floor
			if (i->type != TYPE_LIGHT)      continue; // not a light
			if (!w.bcube.contains_cube(*i)) continue; // not in the walkway
			if (get_floor_for_zval(i->z1()) != get_floor_for_zval(pos.z)) continue; // wrong floor
			i->toggle_lit_state(); // Note: doesn't update indir lighting
			//register_indir_lighting_state_change(i - objs.begin()); // no indir from walkway lights
			if (!found) {register_light_state_change(*i, pos);} // update on first light found
			found = 1;
		}
		return found; // can only be in one walkway
	} // for walkways
	return 0;
}

void building_t::toggle_light_object(room_object_t const &light, point const &sound_pos) { // called by the player
	assert(has_room_geom());
	bool const in_jail(light.z1() < ground_floor_z1 && get_room(light.room_id).get_room_type(0) == RTYPE_JAIL);
	bool const in_basement(light.z1() < ground_floor_z1), in_closet(light.in_closet());
	float const floor_spacing(get_window_vspace());
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators
	bool updated(0), is_lamp(1), is_first_light(1), is_lit(0);

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) { // toggle all lights on this floor of this room
		if (i->room_id != light.room_id) continue; // can we break here if we passed the room?
		if (in_closet != i->in_closet()) continue; // closet + room light are toggled independently

		if (i->type == TYPE_SWITCH && (in_basement || (i->z1() < light.z1() && i->z1() > light.z1() - floor_spacing))) { // toggle switch state
			if (is_lit) {i->flags |= RO_FLAG_OPEN;} else {i->flags &= ~RO_FLAG_OPEN;} // light should be seen and updated before the switch
			continue;
		}
		if (!i->is_light_type() || !i->is_powered()) continue;
		if (i->z2() != light.z2() && !in_jail)       continue; // Note: uses light z2 rather than z1 so that thin lights near doors are handled correctly, except for jails
		i->toggle_lit_state(); // Note: doesn't update indir lighting
		i->flags &= ~RO_FLAG_IS_ACTIVE; // disable motion detection feature if the player manually switches lights off
		register_indir_lighting_state_change(i - interior->room_geom->objs.begin());
		is_lit  = i->is_lit();
		updated = 1;
		if (i->type == TYPE_LAMP) continue; // lamps don't affect room object ambient lighting, and don't require regenerating the vertex data, so skip the step below
		if (i->is_broken2()) {i->light_amt = tfticks + 2.0*fticks;} // next flicker is next frame to avoid capturing the reflection cube map with the light on
		else if (!in_closet) { // no object state change for a broken light
			if (is_first_light) {set_obj_lit_state_to(light.room_id, light.z2(), i->is_lit());} // update object lighting flags as well, for first non-lamp light
			is_first_light = 0;
		}
		is_lamp = 0;
	} // for i
	if (!updated) return; // can we get here?
	register_light_state_change(light, sound_pos, is_lamp);
	//interior->room_geom->modified_by_player = 1; // should light state always be preserved?
}
void building_t::register_light_state_change(room_object_t const &light, point const &sound_pos, bool is_lamp) {
	if (!is_lamp) {interior->room_geom->invalidate_lights_geom();} // recreate light geom with correct emissive properties if not a lamp; deferred until next draw pass
	gen_sound_thread_safe(SOUND_CLICK, local_to_camera_space(sound_pos));
	register_building_sound(sound_pos, 0.1);
	register_reflection_update();
	float const fear_amt((light.is_light_on() ? 1.0 : 0.5)*(is_lamp ? 0.5 : 1.0)); // max fear from lights turning on; lamps are half as much fear

	for (rat_t &rat : interior->room_geom->rats) { // light change scares rats
		if (get_room_containing_pt(rat.pos) == light.room_id) {scare_rat_at_pos(rat, sound_pos, fear_amt, 0);} // scare if in the same room
	}
}

bool building_t::set_room_light_state_to(room_t const &room, float zval, bool make_on) { // called by AI people
	if (!has_room_geom()) return 0; // error?
	if (room.is_hallway)  return 0; // don't toggle lights for hallways, which can have more than one light
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators
	float const window_vspacing(get_window_vspace());
	bool updated(0);

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (i->type != TYPE_LIGHT) continue; // not a light (excludes lamps)
		if (i->flags & (RO_FLAG_IN_CLOSET | RO_FLAG_IN_ELEV)) continue; // skip lights in closets or elevators, these can only be toggled by the player
		if (i->z1() < zval || i->z1() > (zval + window_vspacing) || !room.contains_cube_xy(*i)) continue; // light is on the wrong floor or in the wrong room
		if (i->is_lit() != make_on) {i->toggle_lit_state(); updated = 1;} // Note: doesn't update indir lighting or room light value
	} // for i
	if (updated) {interior->room_geom->invalidate_lights_geom();} // recreate light geom with correct emissive properties; will flag for update next frame
	return updated;
}

void building_t::set_obj_lit_state_to(unsigned room_id, float light_z2, bool lit_state) {
	assert(has_room_geom());
	room_t const &room(get_room(room_id));
	float const light_intensity(room.light_intensity);
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators
	float const obj_zmin(room.is_single_floor ? room.z1() : (light_z2 - get_floor_ceil_gap()));

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (i->room_id != room_id || i->z1() < obj_zmin || i->z1() > light_z2) continue; // wrong room or floor
		if (i->is_obj_model_type()) continue; // light_amt currently does not apply to 3D models; should it?
		if (i->is_exterior      ()) continue; // not lit by interior light
		room_object const type(i->type);
		bool invalidate(0);

		if (type == TYPE_STAIR || type == TYPE_STAIR_WALL || type == TYPE_ELEVATOR || type == TYPE_LIGHT || type == TYPE_BLOCKER || type == TYPE_COLLIDER ||
			type == TYPE_SIGN || type == TYPE_WALL_TRIM || type == TYPE_RAILING || type == TYPE_BLINDS || type == TYPE_SWITCH || type == TYPE_OUTLET ||
			type == TYPE_PG_WALL || type == TYPE_PG_PILLAR || type == TYPE_PG_BEAM || type == TYPE_PARK_SPACE || type == TYPE_RAMP || type == TYPE_VENT ||
			type == TYPE_METAL_BAR || type == TYPE_OFF_PILLAR || type == TYPE_SHELF_WALL || type == TYPE_PAN_SHELF)
		{
			continue; // not a type that uses light_amt
		}
		else if (type == TYPE_WINDOW) {
			if (lit_state) {i->flags |= RO_FLAG_LIT;} else {i->flags &= ~RO_FLAG_LIT;}
			invalidate = 1;
		}
		else {
			float const prev_light_amt(i->light_amt);
			if (lit_state) {i->light_amt += light_intensity;} else {i->light_amt = max((i->light_amt - light_intensity), 0.0f);} // shouldn't be negative, but clamp to 0 just in case
			invalidate = (fabs(i->light_amt - prev_light_amt) > 0.1); // generally always true, but good to have this check/optimization in the future
		}
		if (invalidate) {interior->room_geom->invalidate_draw_data_for_obj(*i);} // Note: can't clear here if called from building AI (not in the draw thread)
	} // for i
}

bool building_room_geom_t::closet_light_is_on(cube_t const &closet) const {
	auto objs_end(get_placed_objs_end()); // skip buttons/stairs/elevators

	for (auto i = objs.begin(); i != objs_end; ++i) {
		if (i->type == TYPE_LIGHT && i->in_closet() && closet.contains_cube(*i)) {return i->is_light_on();}
	}
	return 0;
}

breaker_zone_t building_interior_t::get_circuit_breaker_info(unsigned zone_id, unsigned num_zones, float floor_spacing) const {
	assert(zone_id < num_zones);

	// Note: if there are multiple panels, they will affect the same set of zones; it seems too difficult to assign rooms/zones across panels;
	// this means that zones will follow the state of the last breaker that was toggled to a different state
	if (!elevators.empty()) { // elevators are always zone 0 (lower left or right breaker)
		if (zone_id == 0) return breaker_zone_t(RTYPE_ELEVATOR, 0, 0, -1, 0);
		--zone_id; --num_zones; // exclude elevator
	}
	unsigned const num_rooms(rooms.size());
	if (num_zones == 0 || num_rooms == 0) return breaker_zone_t(); // no zones left, or no rooms
	// wrap around if there are more zones than rooms; this will assign the same room to multiple zones/breakers;
	// labels will use room names on upper floors for wrapped zones; maybe this should also split toggle behavior by floor groups?
	// but that would be extra complex because we would need per-floor room unpowered flags, and it's unclear if the player would even understand how this works
	unsigned const floor_block_ix(zone_id/num_rooms);
	bool const is_dup(zone_id >= num_rooms);
	zone_id = zone_id % num_rooms;
	// determine which rooms this breaker controls;
	// we really should have breakers control lights on separate floors rather than vertical rooms stacks, but this is much easier;
	// note that the first breaker/room (after the elevator) will be the primary hallway in office buildings and will also control all cameras,
	// and the last breaker will be for the extended basement/backrooms if there is one, otherwise the basement/parking garage
	float const rooms_per_zone(max(1.0f, float(num_rooms)/num_zones));
	unsigned const room_start(round_fp(zone_id*rooms_per_zone)), room_end(min((unsigned)round_fp((zone_id+1)*rooms_per_zone), num_rooms));
	if (room_start >= room_end) return breaker_zone_t(); // no rooms
	// pick a room with the highest priority for the label
	unsigned ret_rtype(0), highest_priority(0), pri_room(0);

	for (unsigned r = room_start; r < room_end; ++r) {
		room_t const &room(rooms[r]);
		// use room on the first floor, since it's more likely to be special, unless the zones wrap around (more zones than rooms)
		unsigned const floor_ix(min(floor_block_ix, ((unsigned)round_fp(room.dz()/floor_spacing)-1)));
		unsigned const rtype(room.get_room_type(floor_ix));
		assert(rtype < NUM_RTYPES);
		unsigned const priority(room_priorities[rtype] + 1); // add one to be nonzero
		if (priority > highest_priority) {ret_rtype = rtype; highest_priority = priority; pri_room = r;}
	}
	return breaker_zone_t(ret_rtype, room_start, room_end, pri_room, is_dup);
}
void building_t::toggle_circuit_breaker(bool is_on, unsigned zone_id, unsigned num_zones) {
	assert(has_room_geom());
	breaker_zone_t const zone(interior->get_circuit_breaker_info(zone_id, num_zones, get_window_vspace()));
	if (zone.invalid()) return; // no rooms for this zone; allow duplicates so that all breakers can have an effect

	if (zone.rtype == RTYPE_ELEVATOR) { // disable elevator; as long as we don't place breakers in elevators, the player can't get trapped in an elevator
		interior->elevators_disabled = !is_on;
		interior->room_geom->modified_by_player = 1;
		interior->room_geom->invalidate_lights_geom  ();
		interior->room_geom->update_dynamic_draw_data(); // needed for lit buttons
		auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

		for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
			if (i->type != TYPE_LIGHT || !i->in_elevator() || i->is_lit() == is_on) continue;
			i->flags ^= RO_FLAG_LIT; // toggle elevator light lit state
		}
		return;
	}
	//for (unsigned r = zone.room_start; r < zone.room_end; ++r) {interior->rooms[r].set_powered(is_on);} // update room unpowered flags
	bool updated(0);
	auto objs_start(interior->room_geom->objs.begin());
	auto objs_end  (interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

	for (auto i = objs_start; i != objs_end; ++i) {
		if ((i->is_powered() == is_on) || !zone.matches_room(i->room_id)) continue; // no state change, or wrong zone

		if (i->is_light_type()) { // light
			if (i->in_elevator()) continue; // handled above
			bool const was_on(i->is_light_on());
			i->flags ^= RO_FLAG_NO_POWER; // need to disable this light and not allow the player/AI/motion detector to turn it back on
			bool const state_change(i->is_light_on() != was_on); // update if light on state changed
			updated  |= state_change;
			if (state_change) {register_indir_lighting_state_change(i - objs_start);} // Note: could be slow
		}
		else if (i->is_tv_or_monitor()) { // interactive + drawn powered devices
			if (i->obj_id != 1) {interior->room_geom->invalidate_draw_data_for_obj(*i);}
			i->obj_id = 1; // turn it off
			i->flags ^= RO_FLAG_NO_POWER;
		} // TYPE_VENT_FAN?
		else if (i->type == TYPE_MWAVE || i->type == TYPE_CEIL_FAN || i->type == TYPE_CAMERA || i->type == TYPE_CLOCK || i->type == TYPE_LAVALAMP ||
			i->type == TYPE_FISHTANK || i->type == TYPE_WARN_LIGHT || i->type == TYPE_VENDING || i->type == TYPE_SWITCH || i->type == TYPE_OUTLET)
		{
			i->flags ^= RO_FLAG_NO_POWER; // interactive powered devices; stove is gas and not electric powered
		}
		// Note: stoves use gas rather than electricity and don't need power; lit exit signs are always on
	} // for i
	for (escalator_t &e : interior->escalators) { // check escalators
		if (zone.matches_room(e.room_id)) {e.is_powered = is_on;}
	}
	interior->room_geom->modified_by_player = 1; // I guess we need to set this, to be safe, as this breaker will likely have some effect
	if (!updated) return; // that's it, don't need to update geom
	// since the state of at least one light has changed, it's likely that other geom has been invalidated, so just update it all
	interior->room_geom->invalidate_lights_geom();
	interior->room_geom->invalidate_static_geom();
	interior->room_geom->invalidate_small_geom ();
	interior->room_geom->invalidate_text_geom  ();
}

// doors and other interactive objects

// used for drawing open doors
int building_t::find_ext_door_close_to_point(ext_door_t &door, point const &pos, float dist) const {
	if (doors.empty()) return -1;
	point const query_pt(get_inv_rot_pos(pos));
	int const room_id(get_room_containing_pt(query_pt));
	cube_t room_exp;

	if (room_id >= 0) { // pos is inside a room
		room_exp = get_room(room_id);
		room_exp.expand_by(is_parking() ? 2.0*get_park_struct_wall_thick() : get_wall_thickness()); // make sure it contains the door
	}
	// Note: returns the first exterior door found, assuming there can be at most one within dist of pos
	for (auto d = doors.begin(); d != doors.end(); ++d) {
		cube_t c(d->get_bcube());
		if (room_id >= 0 && !room_exp.contains_cube(c)) continue; // door not in the same room as pos - there is likely a wall between them
		c.expand_by_xy(dist);
		if (c.contains_pt(query_pt)) {door = *d; return (d - doors.begin());}
	} // for d
	return -1; // not found
}
bool building_t::point_near_ext_door(point const &pos, float dist) const { // simplified version of above function
	if (doors.empty()) return 0;
	if (dist == 0.0) {dist = get_door_open_dist();} // default distance if not specified
	point const query_pt(get_inv_rot_pos(pos));

	for (auto d = doors.begin(); d != doors.end(); ++d) {
		if (d->get_bcube().contains_pt_exp(query_pt, dist)) return 1;
	}
	return 0;
}
// used for pedestrians; pos should be outside the building;
// mf_pref: 0=prefer male, 1=prefer female, 2+=no preference
bool building_t::get_building_door_pos_closest_to(point const &target_pos, point &door_pos, bool inc_garage_door, int mf_pref) const {
	float dmin_sq(0.0);

	for (auto d = doors.begin(); d != doors.end(); ++d) {
		if (d->type == tquad_with_ix_t::TYPE_GDOOR && !inc_garage_door) continue; // skip garage doors
		if (d->type == tquad_with_ix_t::TYPE_RDOOR) continue; // skip rooftop doors
		point const center(d->get_bcube().get_cube_center());
		float const dsq(p2p_dist_xy_sq(target_pos, center)); // ignore zval
		if (mf_pref < 2 && is_restroom() && doors.size() == 2 && (mw_restroom_side ^ bool((d - doors.begin()) & 1)) == bool(mf_pref)) continue; // wrong gender
		if (dmin_sq == 0.0 || dsq < dmin_sq) {door_pos = center; dmin_sq = dsq;}
	} // for d
	if (dmin_sq == 0.0) return 0; // doors not added for some reason
	return 1;
}

void building_t::register_open_ext_door_state(bool camera_near_building, point const &camera_bs, float door_open_dist) {
	ext_door_t open_door; // unused
	int const door_ix(camera_near_building ? find_ext_door_close_to_point(open_door, camera_bs, door_open_dist) : -1);
	bool const is_open(door_ix >= 0), ring_doorbell(is_open && is_house && door_ix == 0 && city_action_key); // action key when front door of a house is open
	if (door_ix == open_door_ix && !ring_doorbell) return; // no state change
	unsigned const dix(is_open ? (unsigned)door_ix : (unsigned)open_door_ix);
	assert(dix < doors.size());
	auto const &door(doors[dix]);
	point const door_center(door.get_bcube().get_cube_center());

	if (ring_doorbell) {
		if (!camera_pdu.point_visible_test(door_center + get_camera_coord_space_xlate())) return; // not looking at the door
		gen_sound_thread_safe(SOUND_DOORBELL, local_to_camera_space(door_center)); // convert to camera space
		return;
	}
	static float last_sound_tfticks(0);

	if ((tfticks - last_sound_tfticks) > 0.25*TICKS_PER_SECOND) { // play at most once every 0.25 second
		last_sound_tfticks = tfticks;
		play_door_open_close_sound(door_center, is_open);
		vector3d const normal(door.get_norm());
		bool const dim(fabs(normal.x) < fabs(normal.y)), dir(normal[dim] < 0.0);
		point pos_interior(door_center);
		pos_interior[dim] += (dir ? 1.0 : -1.0)*CAMERA_RADIUS; // move point to the building interior so that it's a valid AI position
		register_building_sound(pos_interior, 0.4); // slightly quieter than interior doors because the user has no control over this
	}
	open_door_ix = door_ix;
}

bool check_obj_dir_dist(point const &closest_to, vector3d const &in_dir, cube_t const &c, point const &center, float dmax) { // Note: only zvals of door are used, no rotate required
	if (!c.closest_dist_less_than(closest_to, dmax)) return 0; // too far
	if (in_dir == zero_vector) return 1; // no direction filter specified
	point vis_pt(center.x, center.y, closest_to.z); // use query point zval
	max_eq(vis_pt.z, c.z1()); // clamp visibility test point to z-range of door to allow the player to open the door even looking at the top or bottom of it
	min_eq(vis_pt.z, c.z2());
	return (dot_product(in_dir, (vis_pt - closest_to).get_norm()) > 0.5); // door is not in the correct direction, skip
}

bool can_open_bathroom_stall_or_shower(room_object_t const &stall, point const &pos, vector3d const &from_dir) {
	if (stall.is_broken()) return 0; // broken, can't open
	// Note: since there currently aren't any objects the player can push/pull in bathrooms, we don't need to check if the door is blocked from opening; may need to revisit later
	bool dim(0), dir(0); // dim/dir that door is on
	if      (stall.type == TYPE_STALL ) {dim = stall.dim; dir = !stall.dir;} // bathroom stall
	else if (stall.type == TYPE_SHOWER) { // shower stall; TYPE_SHOWERTUB can't be opened
		dim = (stall.dx() < stall.dy());
		dir = !(dim ? stall.dir : stall.dim); // xdir=stall.dim, ydir=stall.dir
	}
	else {assert(0);}
	point door_center;
	door_center[ dim] = stall.d[dim][dir];
	door_center[!dim] = stall.get_center_dim(!dim);
	door_center.z = pos.z;
	return (dot_product_ptv(from_dir, door_center, pos) > 0.0); // facing the stall door
}
bool can_use_shower_stall(room_object_t const &stall, point const &pos, vector3d const &from_dir) {
	return (stall.type == TYPE_STALL && stall.in_jail() && stall.contains_pt(pos) && (from_dir[stall.dim] > 0.0) == stall.dir);
}
bool can_open_or_use_bathroom_stall_or_shower(room_object_t const &stall, point const &pos, vector3d const &from_dir) {
	return (can_open_bathroom_stall_or_shower(stall, pos, from_dir) || can_use_shower_stall(stall, pos, from_dir));
}

bool building_t::chair_can_be_rotated(room_object_t const &chair) const {
	if (chair.rotates()) return 1;
	// check if blocked by another object such as a desk
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (i->type != TYPE_DESK && i->type != TYPE_TABLE && i->type != TYPE_CONF_TABLE) continue; // these should be the only objects a chair can be pushed under
		if (i->intersects(chair)) return 0;
	}
	return 1;
}

void building_t::run_player_interact_logic(point const &camera_bs) {
	update_security_cameras(camera_bs);
	if (::toggle_room_light) {toggle_room_light(camera_bs);}
	if (building_action_key) {apply_player_action_key(camera_bs, cview_dir, (building_action_key-1), 0);} // check_only=0
	else {can_do_building_action = apply_player_action_key(camera_bs, cview_dir, 0, 1);} // mode=0, check_only=1
	player_pickup_object(camera_bs, cview_dir);
	if (animate2) {update_player_interact_objects(camera_bs);} // update dynamic objects if the player is in the building
}

point ray_ortho_plane_int(point const &p1, point const &p2, float plane_val, unsigned dim) {
	float const t((plane_val - p1[dim])/(p2[dim] - p1[dim]));
	return p1 + t*(p2 - p1);
}

// called for the player; mode: 0=normal, 1=pull
bool building_t::apply_player_action_key(point const &closest_to_in, vector3d const &in_dir_in, int mode, bool check_only, bool no_check_conn_building) {
	if (!interior) return 0; // error?
	float const dmax(4.0*CAMERA_RADIUS), floor_spacing(get_window_vspace());
	float closest_dist_sq(0.0), t(0.0); // t is unused
	unsigned door_ix(0), obj_ix(0);
	bool found_item(0), is_obj(0);
	vector3d in_dir(in_dir_in);
	point closest_to(closest_to_in);
	maybe_inv_rotate_pos_dir(closest_to, in_dir);
	point const query_ray_end(closest_to + dmax*in_dir);

	if (mode == 0) { // if the player is in the closet, only the closet door can be opened
		for (auto i = interior->doors.begin(); i != interior->doors.end(); ++i) {
			if (player_in_closet && !i->is_closet_door())         continue; // only allow the player to open closet doors when in the closet
			float const door_z2(i->z2() + (i->on_stairs ? 0.25*floor_spacing : 0.0)); // increase height when on stairs; needed for steep basement stairs
			if (i->z1() > closest_to.z || door_z2 < closest_to.z) continue; // wrong floor, skip
			point const center(i->get_cube_center());
			float const dist_sq(p2p_dist_sq(closest_to, center));
			if (found_item && dist_sq >= closest_dist_sq) continue; // not the closest
			if (!check_obj_dir_dist(closest_to, in_dir, *i, center, (player_in_closet ? 0.5 : 1.0)*dmax)) continue; // door not in the correct direction or too far away
			point const p_int(ray_ortho_plane_int(closest_to, query_ray_end, i->get_center_dim(i->dim), i->dim)); // use intersect point to avoid intersecting far wall
			if (check_for_wall_ceil_floor_int(closest_to, p_int, 1, 1, 1, 0)) continue; // pbgr_walls=1, transparent=1, bars=1, doors=0
			cube_t const door_bcube(i->get_true_bcube()); // expand to nonzero area

			if (!door_bcube.line_intersects(closest_to, query_ray_end)) { // if camera ray doesn't intersect the door frame, check for ray intersection with opened door
				if (!i->open || (closest_to[i->dim] < i->d[i->dim][i->open_dir]) == i->open_dir) continue; // closed, or player not on the side the door opens to
				tquad_with_ix_t const door(set_interior_door_from_cube(*i));
				if (!line_poly_intersect(closest_to, query_ray_end, door.pts, door.npts, door.get_norm(), t)) continue; // test camera ray intersection with door plane
			}
			closest_dist_sq = dist_sq;
			door_ix    = (i - interior->doors.begin());
			found_item = 1;
		} // for i
	}
	if (has_room_geom()) { // check for closet doors in houses, bathroom stalls in office buildings, and other objects that can be interacted with
		vect_room_object_t &objs(interior->room_geom->objs), &expanded_objs(interior->room_geom->expanded_objs);
		auto objs_end(interior->room_geom->get_stairs_start());
		cube_t active_area;

		// make a first pass over all the large objects to determine if the player is inside one; in that case, the player can't reach out and interact with an object outside it
		for (auto i = objs.begin(); i != objs_end; ++i) {
			if (i->type != TYPE_STALL && i->type != TYPE_SHOWER && i->type != TYPE_ELEVATOR && !(i->type == TYPE_CLOSET && i->is_open())) continue; // TYPE_CUBICLE?
			if (!i->contains_pt(closest_to)) continue;
			active_area = *i;
			break; // there can be only one - done
		}
		for (unsigned vect_id = 0; vect_id < 2; ++vect_id) {
			if (mode > 0) continue; // pull object only mode, skip this step
			auto const &obj_vect((vect_id == 1) ? expanded_objs : objs);
			unsigned const obj_id_offset((vect_id == 1) ? objs.size() : 0);
			auto obj_vect_end((vect_id == 1) ? expanded_objs.end() : objs.end()); // include all objects because blinds are added at the end

			for (auto i = obj_vect.begin(); i != obj_vect_end; ++i) {
				room_object const type(i->type);
				
				if (cur_player_building_loc.room_ix >= 0 && i->room_id != cur_player_building_loc.room_ix && type != TYPE_BUTTON) { // not in the same room as the player
					// allow interacting with items on a mall restaurant counter between the mall concourse and room
					bool const on_restaurant_counter(player_in_mall && cur_player_building_loc.room_ix == interior->ext_basement_hallway_room_id &&
						interior->obj_on_restaurant_counter(*i));
					if (!on_restaurant_counter) continue;
				}
				if (!active_area.is_all_zeros() && !i->intersects(active_area)) continue; // out of reach for the player
				// check for objects not in the attic when the player is in the attic and vice versa
				if (bool(player_in_attic) != i->in_attic() && type != TYPE_ATTIC_DOOR) continue;
				bool keep(0);
				// box can only be opened once; check first so that selection works for boxes in closets; boxes flagged as used can't be opened
				if (type == TYPE_BOX && !i->is_open() && !i->is_used()) {keep = 1;}
				else if (type == TYPE_CLOSET) {
					if (i->is_small_closet()) continue; // uses regular door now
					if (in_dir.z > 0.5)       continue; // not looking up at the light
					keep = 1; // closet door can be opened
				}
				else if (!player_in_closet) {
					if      ((type == TYPE_TOILET || type == TYPE_URINAL) && !i->is_broken() && !i->in_mall()) {keep = 1;} // toilet/urinal can be flushed unless broken or in store
					else if (type == TYPE_STALL && i->shape != SHAPE_SHORT && can_open_or_use_bathroom_stall_or_shower(*i, closest_to, in_dir)) {keep = 1;} // bathroom stall can be opened
					else if ((i->is_sink_type() || type == TYPE_TUB) && !i->in_mall()) {keep = 1;} // sink/tub, not in mall appliance/plumbing store
					else if (i->is_light_type() || type == TYPE_LAVALAMP) {keep = 1;} // room light or lamp
					else if (type == TYPE_FISHTANK && i->has_lid()) {keep = 1;} // fishtank with a lid and light
					else if (type == TYPE_PICTURE || type == TYPE_TPROLL || type == TYPE_MWAVE || type == TYPE_TV || type == TYPE_MONITOR || type == TYPE_BLINDS ||
						type == TYPE_SWITCH || type == TYPE_BOOK || type == TYPE_BRK_PANEL || type == TYPE_BREAKER || type == TYPE_ATTIC_DOOR || type == TYPE_OFF_CHAIR ||
						type == TYPE_WFOUNTAIN || type == TYPE_VENDING || type == TYPE_MED_CAB || type == TYPE_LOCKER || type == TYPE_TCAN || type == TYPE_CASHREG ||
						type == TYPE_COM_FRIDGE || type == TYPE_HAND_DRYER || type == TYPE_TV_REMOTE || type == TYPE_PUNCH_BAG || type == TYPE_ALARM_CLK) {keep = 1;}
					else if ((type == TYPE_STOVE || type == TYPE_SHOWER || type == TYPE_SHOWERTUB /*|| type == TYPE_FRIDGE*/) && !i->in_mall()) {keep = 1;} // not in plumbing store
					else if (type == TYPE_O_SHOWER && i->contains_pt(closest_to)) {keep = 1;} // only if standing inside
					else if (type == TYPE_LG_BALL && i->has_dstate()) {keep = 1;}
					else if (type == TYPE_BUTTON && i->in_elevator() == bool(player_in_elevator)) {keep = 1;} // check for buttons inside/outside elevator
					else if (type == TYPE_PIZZA_BOX && !i->was_expanded()) {keep = 1;} // can't open if on a shelf
					else if (i->is_parked_car() && !i->is_broken())        {keep = 1;} // parked car with unbroken windows
					else if (!check_only && type == TYPE_SHELFRACK && !i->obj_expanded()) {keep = 1;} // expand shelfrack when action key is actually applied
					else if (type == TYPE_POOL_BALL && player_has_pool_cue()) {keep = 1;} // can only push pool ball if holding a pool cue
					else if (type == TYPE_FALSE_DOOR && !i->is_open() && !((i->flags & RO_FLAG_WALKWAY) && i->is_interior())) {keep = 1;} // skip walkway only decal doors
					else if (type == TYPE_DWASHER) {keep = 1;} // bare dishwasher, in an appliance store
					else if (type == TYPE_OUTLET && player_holding_lit_flashlight() && i->is_powered()) {keep = 1;} // recharge flashlight
				}
				else if (type == TYPE_LIGHT) {keep = 1;} // closet light
				if (!keep) continue;
				cube_t obj_bc(*i), dishwasher;
				if (type == TYPE_KSINK && get_dishwasher_for_ksink(*i, dishwasher) && dishwasher.line_intersects(closest_to, query_ray_end)) {obj_bc = dishwasher;}
				else if (type == TYPE_KSINK || type == TYPE_BRSINK || type == TYPE_VANITY) {obj_bc = get_sink_cube(*i);} // the sink itself is actually smaller
				// shrink lamps in XY to a cube interior to their building cylinder to make drawers under lamps easier to select
				else if (type == TYPE_LAMP      ) {obj_bc.expand_by(vector3d(-i->dx(), -i->dy(), 0.0)*(0.5*(1.0 - 1.0/SQRT2)));}
				else if (type == TYPE_ATTIC_DOOR) {obj_bc = get_attic_access_door_cube(*i, 1);} // inc_ladder=1, to make it easier to select when in the attic
				else if (type == TYPE_SHOWERTUB ) {obj_bc.z1() += 0.4*i->dz();} // use upper part so that tub can be interacted with as well
				point center;

				if (type == TYPE_CLOSET) {
					center = i->get_cube_center();
					center[i->dim] = i->d[i->dim][i->dir]; // use center of door, not center of closet
				}
				else {center = obj_bc.closest_pt(closest_to);}
				if (fabs(center.z - closest_to.z) > 0.7*floor_spacing) continue; // wrong floor
				// use dmax for closets and open breaker boxes to prioritize objects inside
				bool const low_priority (type == TYPE_CLOSET || (type == TYPE_BRK_PANEL && i->is_open()));
				bool const high_priority(type == TYPE_BUTTON || type == TYPE_SWITCH);
				float const dist_sq(low_priority ? dmax*dmax : p2p_dist_sq(closest_to, center)*(high_priority ? 0.1 : 1.0));
				if (found_item && dist_sq >= closest_dist_sq)          continue; // not the closest
				if (!obj_bc.closest_dist_less_than(closest_to, dmax))  continue; // too far
				if (in_dir != zero_vector && !obj_bc.line_intersects(closest_to, query_ray_end)) continue; // player is not pointing at this object
				// checking for office chair rotation is expensive, so it's done last, just before updating closest
				if (type == TYPE_OFF_CHAIR && !chair_can_be_rotated(*i)) continue;
				//if (check_for_wall_ceil_floor_int(closest_to, query_ray_end)) continue; // skip if it's on the other side of a wall, ceiling, or floor; too strong
				if (check_for_interact_blocker(closest_to, center, 1, 1, 1, 0)) continue; // inc_pg_br_walls=1, inc_tranparent=1, inc_bars=1, inc_doors=0
				if (type == TYPE_BUTTON && dot_product_ptv(i->get_dir(), closest_to, center) < 0.0) continue; // can't press from behind
				if (type == TYPE_SWITCH && dot_product_ptv(i->get_dir(), closest_to, center) > 0.0) continue; // can't press from behind (inverted from button dir)
				if (type == TYPE_BOX    && object_has_something_on_it(*i, obj_vect, obj_vect_end))  continue; // check for another box or crate stacked on this box
				closest_dist_sq = dist_sq;
				obj_ix = (i - obj_vect.begin()) + obj_id_offset;
				is_obj = found_item = 1;
			} // for i
		} // for vect_id
		if (!player_in_closet && mode == 0) {
			float const drawer_dist(found_item ? sqrt(closest_dist_sq) : 2.5*CAMERA_RADIUS);
			
			if (interior->room_geom->open_nearest_drawer(*this, closest_to, in_dir, drawer_dist, 0, check_only)) { // drawer is closer - open or close it
				return (check_only ? 1 : 0); // check_only returns 1 here because this counts as interactive
			}
		}
		if (!found_item && !check_only && !player_in_closet) {move_nearest_object(closest_to, in_dir, 3.0*CAMERA_RADIUS, mode);} // try to move an object instead
	}
	if (!found_item) { // no door or object found
		if (no_check_conn_building)   return 0; // avoid infinite recursion
		building_t *const conn_building(get_conn_bldg_for_pt(closest_to)); // check for door in connected building; should we check if room is ext conn first?
		if (conn_building == nullptr) return 0; // no other building
		return conn_building->apply_player_action_key(closest_to_in, in_dir_in, mode, check_only, 1); // chain call to the other building; no_check_conn_building=1
	}
	if (check_only) return 1;

	if (is_obj) { // interactive object
		if (!interact_with_object(obj_ix, closest_to, query_ray_end, in_dir)) return 0; // generate sound from the player height
	}
	else { // interior door
		door_t &door(interior->doors[door_ix]);
		if (!player_can_open_door(door)) return 0; // locked/blocked
		if (door.is_padlocked() && !door.open) {remove_padlock_from_door(door_ix, closest_to);}
		if (door.locked && !player_has_room_key()) {door.locked = 0;} // don't lock door when closing, to prevent the player from locking themselves in a room
		toggle_door_state(door_ix, 1, 1, closest_to); // toggle state if interior door; player_in_this_building=1, by_player=1, at player pos
		//interior->room_geom->modified_by_player = 1; // should door state always be preserved?
	}
	return 1;
}

void make_object_dynamic(room_object_t &obj, building_interior_t &interior) {
	if (obj.is_dynamic()) return; // already dynamic
	obj.flags |= RO_FLAG_DYNAMIC;
	interior.update_dynamic_draw_data();
	interior.room_geom->invalidate_small_geom();
}
void obj_dynamic_to_static(room_object_t &obj, building_interior_t &interior) {
	obj.flags &= ~RO_FLAG_DYNAMIC; // clear dynamic flag
	interior.update_dynamic_draw_data(); // remove from dynamic objects and schedule an update
	interior.room_geom->invalidate_small_geom(); // add to small static objects
}

void building_t::play_flush_sound(room_object_t const &obj) const {
	bool const is_urinal(obj.type == TYPE_URINAL); // urinal is quieter and higher pitch
	gen_sound_thread_safe(SOUND_FLUSH, local_to_camera_space(obj.get_cube_center()), (is_urinal ? 0.5 : 1.0), (is_urinal ? 1.25 : 1.0));
}

bool building_t::interact_with_object(unsigned obj_ix, point const &int_pos, point const &query_ray_end, vector3d const &int_dir) {
	auto &obj(get_room_object_by_index(obj_ix));
	point const sound_origin(get_cube_center_zval(obj, int_pos.z)), local_center(local_to_camera_space(sound_origin)); // generate sound from the player height
	room_object const type(obj.type);
	float sound_scale(0.0); // for building sound level
	bool update_draw_data(0);
	cube_t dishwasher;

	if (type == TYPE_TOILET || type == TYPE_URINAL) { // toilet/urinal can be flushed, but otherwise is not modified
		play_flush_sound(obj);
		sound_scale = 0.5;
		refill_thirst(1); // player can drink from toilet or urinal only if low
	}
	else if ((type == TYPE_KSINK && get_dishwasher_for_ksink(obj, dishwasher) && dishwasher.line_intersects(int_pos, query_ray_end)) || type == TYPE_DWASHER) { // dishwasher
		gen_sound_thread_safe_at_player(SOUND_METAL_DOOR, 0.2, 0.75);
		obj.flags       ^= RO_FLAG_OPEN; // toggle open/closed
		sound_scale      = 0.5;
		update_draw_data = 1;

		if (type == TYPE_DWASHER) {} // no dishes in bare dishwasher
		// since TYPE_KSINK already uses the RO_FLAG_EXPANDED flag for cabinet doors, we have to use the RO_FLAG_USED for dishwasher expansion
		else if (obj.is_open() && !obj.is_used()) { // newly opened
			interior->room_geom->expand_dishwasher(obj, dishwasher);
			obj.flags |= RO_FLAG_USED; // can't expand again
		}
		else if (!obj.is_open() && obj.is_used()) { // closed
			interior->room_geom->unexpand_dishwasher(obj, dishwasher);
			obj.flags &= ~RO_FLAG_USED; // can now expand again
		}
	}
	else if (obj.is_sink_type() || type == TYPE_TUB) { // sink or tub
		if (type == TYPE_TUB && !obj.is_active()) {
			gen_sound_thread_safe(SOUND_SINK, local_center); // play sound when turning the tub on
			
			if (obj.state_flags < 4) { // water level is 0-4
				++obj.state_flags;
				interior->room_geom->invalidate_static_geom();

				if (type == TYPE_TUB && obj_ix+2 < interior->room_geom->objs.size() ) { // move rubber duck with the water level
					room_object_t &duck(get_room_object_by_index(obj_ix + 2)); // should be {tub, blocker, [duck], [soap]}
					if (duck.type == TYPE_RUB_DUCK) {duck.translate_dim(2, (get_tub_water_zval(obj) - (duck.z1() + 0.25*duck.dz())));} // 25% below water
				}
			}
			refill_thirst(1); // player can drink from tub only if low
		}
		if (obj.is_sink_type()) {
			obj.flags ^= RO_FLAG_IS_ACTIVE; // toggle active bit, only for sinks for now

			if (obj.is_active() && (obj.state_flags & sink_water_state_bit) == 0) { // no water yet
				obj.state_flags ^= sink_water_state_bit; // mark as filled with water
				interior->room_geom->invalidate_static_geom();
			}
			refill_thirst(); // player can drink from sink
		}
		sound_scale = 0.4;
	}
	else if (obj.is_light_type()) {
		toggle_light_object(obj, obj.get_cube_center());
		sound_scale = 0.0; // sound has already been registered above
	}
	else if (type == TYPE_TPROLL) {
		if (!obj.is_hanging() && !obj.was_expanded()) {
			gen_sound_thread_safe(SOUND_FOOTSTEP, local_center, 0.5, 1.5); // could be better
			obj.flags |= RO_FLAG_HANGING; // pull down the roll
			update_draw_data = 1;
		}
		sound_scale = 0.0; // no sound
	}
	else if (type == TYPE_PICTURE) { // tilt the picture
		obj.flags |= RO_FLAG_RAND_ROT;
		++obj.item_flags; // choose a different random rotation
		gen_sound_thread_safe(SOUND_SLIDING, local_center, 0.25, 2.0); // higher pitch
		sound_scale      = 0.0; // no sound
		update_draw_data = 1;
	}
	else if (type == TYPE_OFF_CHAIR) { // handle rotate of office chair
		office_chair_rot_rate += 0.1;
		obj.flags |= RO_FLAG_ROTATING; // Note: this is a model, no need to regen vertex data
		gen_sound_thread_safe(SOUND_SQUEAK, local_center, 0.25, 0.5); // lower pitch
		sound_scale = 0.2;
	}
	else if (type == TYPE_MWAVE) {
		cube_t const panel(get_mwave_panel_bcube(obj));

		if (!panel.line_intersects(int_pos, query_ray_end)) { // not pointing at the panel - open and close the door
			obj.flags       ^= RO_FLAG_OPEN; // toggle open/closed
			update_draw_data = 1;
			gen_sound_thread_safe((obj.is_open() ? (unsigned)SOUND_DOOR_OPEN : (unsigned)SOUND_DOOR_CLOSE), local_center, 0.5, 1.6);
		}
		else if (obj.is_powered()) { // pointing at the panel - make it beep
			gen_sound_thread_safe(SOUND_BEEP, local_center, 0.25);
			sound_scale = 0.6;
		}
	}
	else if (type == TYPE_CASHREG) {
		if (obj.is_powered() && (int_dir[obj.dim] > 0.0) == obj.dir) { // make it beep if standing behind the register
			gen_sound_thread_safe(SOUND_BEEP, local_center, 0.25);
			sound_scale = 0.6;
		}
	}
	else if (type == TYPE_VENDING) {
		if (obj.is_powered()) {
			if (!use_vending_machine(obj)) return 0;
			gen_sound_thread_safe(SOUND_BEEP, local_center, 0.25, 0.85);
			sound_scale = 0.6;
		}
	}
	else if (type == TYPE_COM_FRIDGE) { // toggle glass panel doors on two sides
		cube_t doors[2];
		get_comm_fridge_doors(obj, doors);
		unsigned hit_door(2); // 0=lo, 1=hi, 2=neither
		float best_tmin(1.0), tmin(0.0), tmax(1.0);

		for (unsigned d = 0; d < 2; ++d) {
			if (get_line_clip(int_pos, query_ray_end, doors[d].d, tmin, tmax) && tmin < best_tmin) {best_tmin = tmin; hit_door = d;}
		}
		if (hit_door < 2) { // one door was hit
			obj.drawer_flags ^= (1 << hit_door);
			sound_scale       = 0.2;
			gen_sound_thread_safe_at_player(SOUND_SLIDING, 0.4);
			interior->room_geom->invalidate_small_geom(); // only small objs changed
		}
	}
	else if (type == TYPE_LOCKER) {
		if (!obj.is_open() && (obj.flags & RO_FLAG_NONEMPTY)) { // RO_FLAG_NONEMPTY indicates locked			
			if (player_has_room_key() & (1 << LOCKER_KEY_IX)) { // unlock with a locker key
				print_text_onscreen("Unlocked", GREEN, 1.0, 1.5*TICKS_PER_SECOND, 0);
				assert(obj_ix > 0);
				auto& padlock(get_room_object_by_index(obj_ix - 1)); // padlock should be the previous object
				obj    .flags &= ~RO_FLAG_NONEMPTY ; // locker is unlocked
				padlock.flags &= ~RO_FLAG_IS_ACTIVE; // no longer attached
				padlock.translate_dim(2, (obj.z1() - padlock.z1())); // move to the floor at the base of the door
				interior->room_geom->invalidate_model_geom();
			}
			else {
				print_text_onscreen("It's locked", RED, 1.0, 1.5*TICKS_PER_SECOND, 0);
				gen_sound_thread_safe_at_player(SOUND_METAL_DOOR, 0.25, 2.5);
				return 0;
			}
		}
		gen_sound_thread_safe_at_player(SOUND_METAL_DOOR, 0.75);
		if (!obj.is_open()) {interior->room_geom->expand_object(obj, *this);}
		obj.flags       ^= RO_FLAG_OPEN; // toggle open/closed
		sound_scale      = 0.75;
		update_draw_data = 1;
	}
	else if (type == TYPE_TCAN) {
		trash_held_object(obj); // sounds are handled inside this call
	}
	else if (type == TYPE_STOVE) { // toggle burners; doesn't need power
		float const height(obj.dz());
		bool const dim(obj.dim), dir(obj.dir);
		unsigned burner_id(0);
		float tmin(1.0);
		
		for (unsigned w = 0; w < 2; ++w) { // width dim
			for (unsigned d = 0; d < 2; ++d) { // depth dim
				bool wv(bool(w) ^ dim ^ dir ^ 1), dv(bool(d) ^ dir);
				cube_t c(obj);
				set_cube_zvals(c, (c.z1() + 0.7*height), (c.z1() + 0.8*height)); // select the cook top area
				((dim ? wv : dv) ? c.x1() : c.x2()) = c.xc();
				((dim ? dv : wv) ? c.y1() : c.y2()) = c.yc();
				float cur_tmin(0.0), cur_tmax(1.0);
				if (!get_line_clip(int_pos, query_ray_end, c.d, cur_tmin, cur_tmax) || tmin < cur_tmin) continue;
				tmin      = cur_tmin;
				burner_id = (2U*w + d); // this point intersects earlier - select this burner
			} // for d
		} // for w
		if (tmin < 1.0) { // found an intersection
			unsigned const flag_mask(1U<<burner_id);
			bool const is_on(obj.item_flags & flag_mask);
		
			if (is_on) { // currently on, turn off
				obj.item_flags &= ~flag_mask;
				gen_sound_thread_safe(SOUND_CLICK, local_center, 0.75);
				sound_scale = 0.1;
			}
			else { // currently off, turn on
				obj.item_flags |= flag_mask;
				gen_sound_thread_safe(SOUND_HISS, local_center, 0.25, 0.6);
				sound_scale = 0.3;
			}
		}
	}
	else if (type == TYPE_FRIDGE) { // Note: not supported by the current model
		obj.flags       ^= RO_FLAG_OPEN; // toggle open/closed
		update_draw_data = 1;
		gen_sound_thread_safe((obj.is_open() ? (unsigned)SOUND_DOOR_OPEN : (unsigned)SOUND_DOOR_CLOSE), local_center, 0.4, 0.67);
	}
	else if (obj.is_tv_or_monitor()) {
		if (obj.is_powered()) {
			if (!obj.is_broken()) { // no visual effect if broken, but still clicks
				if (type == TYPE_MONITOR && (obj.obj_id & 1)) {--obj.obj_id;} // toggle on and off, but don't change the desktop
				else {++obj.obj_id;} // toggle on/off, and also change the picture
				update_draw_data = 1;
			}
			gen_sound_thread_safe(SOUND_CLICK, local_center, 0.5);
		}
	}
	else if (type == TYPE_TV_REMOTE) { // remote interacts with the associated TV
		room_object_t const &tv(get_room_object_by_index(obj.item_flags));
		if (tv.type == TYPE_TV) {return interact_with_object(obj.item_flags, int_pos, query_ray_end, int_dir);}
	}
	else if (type == TYPE_BUTTON) { // Note: currently, buttons are only used for elevators and mall store gates
		sound_scale = 0.05; // very quiet, unless set in gate opening/closing case below

		if (obj.in_mall()) { // mall store gate
			if (obj.is_powered()) { // check if gate is powered; currently always true
				assert(has_mall());
				auto &doorways(interior->mall_info->store_doorways);
				assert(obj.room_id < doorways.size());
				store_doorway_t &doorway(doorways[obj.room_id]);
				bool const up_dir(obj.flags & RO_FLAG_ADJ_TOP);

				if (doorway.press_button(up_dir)) {
					interior->room_geom->invalidate_door_geom();
					interior->door_state_updated = 1;
					//invalidate_nav_graph();
					gen_sound_thread_safe(SOUND_METAL_DOOR, local_to_camera_space(doorway.get_cube_center()), 1.0);
					sound_scale = 1.0; // very loud
				}
			}
		}
		else if (!obj.is_active() && !interior->elevators_disabled) { // elevator button; update if not already active
			register_button_event(obj);
			obj.flags |= RO_FLAG_IS_ACTIVE;
			interior->room_geom->invalidate_draw_data_for_obj(obj); // need to regen object data due to lit state change; don't have to set modified_by_player
		}
		gen_sound_thread_safe_at_player(SOUND_CLICK, 0.5);
	}
	else if (type == TYPE_SWITCH) {
		// should select the correct light(s) for the room containing the switch
		toggle_room_light(obj.get_cube_center(), 1, obj.room_id, 0, obj.in_closet(), obj.in_attic()); // exclude lamps; select closet lights if a closet light switch
		gen_sound_thread_safe_at_player(SOUND_CLICK, 0.7);
		//obj.flags       ^= RO_FLAG_OPEN; // toggle on/off - now handled by toggle_room_light()
		sound_scale      = 0.1;
		update_draw_data = 1;
	}
	else if (type == TYPE_BREAKER) {
		obj.flags       ^= RO_FLAG_OPEN; // toggle on/off
		sound_scale      = 0.25;
		update_draw_data = 1;
		gen_sound_thread_safe_at_player(SOUND_CLICK, 1.0);
		toggle_circuit_breaker(obj.is_open(), obj.obj_id, obj.item_flags);
	}
	else if (type == TYPE_OUTLET) {
		gen_sound_thread_safe_at_player(SOUND_NEON_SIGN, 1.0); // electric buzz sound
		recharge_flashlight();
	}
	else if (type == TYPE_BLINDS) { // see building_t::add_window_blinds()
		if (!adjust_blinds_state(obj_ix)) return 0;
		gen_sound_thread_safe_at_player(SOUND_SLIDING, 0.5);
		sound_scale      = 0.3;
		update_draw_data = 1;
	}
	else if (type == TYPE_BOOK) {
		if (!obj.is_open()) { // check if there's space to open the book
			room_object_t open_area(obj); // the area that must be clear if we want to open this book
			open_area.z1() += 0.75*obj.dz(); // shift the bottom up to keep it from intersecting whatever this book is resting on
			open_area.translate_dim(obj.dim, 1.01*(obj.dir ? -1.0 : 1.0)*obj.get_sz_dim(obj.dim)); // translate more than width to keep it from overlapping obj
			if (!is_obj_pos_valid(open_area, 0, 1, 0)) return 0; // intersects some part of the building; keep_in_room=0, allow_block_door=1, check_stairs=0
			if (overlaps_any_placed_obj(open_area))    return 0;
		}
		if (!check_for_water_splash(sound_origin, 0.4, 1)) {gen_sound_thread_safe_at_player(SOUND_OBJ_FALL, 0.25);} // splash or drop; full_room_height=1
		obj.flags       ^= RO_FLAG_OPEN; // toggle open/closed
		sound_scale      = 0.1; // very little sound
		update_draw_data = 1;
	}
	else if (obj.is_shower()) { // shower
		// if (interior->room_geom->cube_intersects_moved_obj(c_test)) continue; // not yet needed
		if (type == TYPE_SHOWER && can_open_bathroom_stall_or_shower(obj, int_pos, int_dir)) { // open/close shower door; doesn't affect lighting since it's transparent
			obj.flags       ^= RO_FLAG_OPEN; // toggle open/close
			sound_scale      = 0.35;
			update_draw_data = 1;
			play_open_close_sound(obj, sound_origin);
		}
		else { // turn on shower water
			if (type == TYPE_SHOWER) { // closed shower only
				gen_sound_thread_safe_at_player(SOUND_SINK);
				sound_scale = 0.5;
				if (!obj.is_open()) {register_achievement("Squeaky Clean");}

				if (!obj.state_flags) {
					obj.state_flags = 1; // mark as filled with water
					interior->room_geom->invalidate_static_geom();
				}
			}
			if (type == TYPE_O_SHOWER) {obj.flags ^= RO_FLAG_IS_ACTIVE;} // open shower; toggle active bit
			gen_sound_thread_safe_at_player(SOUND_SQUEAK);
		}
	}
	else if (type == TYPE_SHOWERTUB) { // open/close curtains
		bool const side(query_ray_end[!obj.dim] > obj.get_center_dim(!obj.dim));
		if (obj.taken_level & (1 << unsigned(side))) return 0; // already taken
		room_object_t new_obj(obj);
		new_obj.flags ^= (side ? RO_FLAG_IS_ACTIVE : RO_FLAG_OPEN); // toggle open/close using two different flags for the left vs. right curtains
		update_room_object_and_update_indir_lighting(obj, new_obj);
		gen_sound_thread_safe_at_player(SOUND_SLIDING, 0.5, 1.5);
		sound_scale      = 0.4;
		update_draw_data = 1;
	}
	else if (type == TYPE_BOX) {
		if (!check_for_water_splash(sound_origin, 0.6)) {gen_sound_thread_safe_at_player(SOUND_OBJ_FALL, 0.5);}
		obj.flags       |= RO_FLAG_OPEN; // mark as open
		sound_scale      = 0.2;
		update_draw_data = 1;
	}
	else if (type == TYPE_PIZZA_BOX) {
		gen_sound_thread_safe_at_player(SOUND_SLIDING, 0.1);
		obj.flags       ^= RO_FLAG_OPEN; // toggle open/close
		sound_scale      = 0.0; // no sound
		update_draw_data = 1;
	}
	else if (can_use_shower_stall(obj, int_pos, int_dir)) { // prison shower stall; turn on water if facing inside
		gen_sound_thread_safe_at_player(SOUND_SINK);
		gen_sound_thread_safe_at_player(SOUND_SQUEAK);
		sound_scale = 0.5;
		if (!obj.is_open()) {register_achievement("Squeaky Clean");}
	}
	else if (type == TYPE_CLOSET || type == TYPE_STALL) {
		if (!obj.is_open()) { // not yet open
			// remove any spraypaint or marker that's on the door; would be better if we could move it with the door, or add it back when the door is closed
			cube_t door;
			if (type == TYPE_CLOSET) {door = get_open_closet_door(obj);}
			else { // stall
				door = obj;
				set_wall_width(door, obj.d[obj.dim][!obj.dir], 0.025*obj.dz(), obj.dim); // front wall; close enough
			}
			door.expand_in_dim(obj.dim, get_wall_thickness());
			remove_paint_in_cube(door, 1); // use the door before it's opened; inc_bullet_holes=1
		}
		room_object_t new_obj(obj);
		new_obj.flags ^= RO_FLAG_OPEN; // toggle open/close
		update_room_object_and_update_indir_lighting(obj, new_obj);

		if (type == TYPE_CLOSET) {
			interior->room_geom->expand_object(obj, *this); // expand any boxes so that the player can pick them up
			sound_scale = 0.25; // closets are quieter, to allow players to more easily hide
		}
		play_open_close_sound(obj, sound_origin);
		update_draw_data = 1;
	}
	else if (type == TYPE_MED_CAB) { // medicine cabinet
		obj.flags ^= RO_FLAG_OPEN; // toggle open/close
		interior->room_geom->expand_object(obj, *this);
		play_open_close_sound(obj, sound_origin);
		sound_scale      = 0.4;
		update_draw_data = 1;
	}
	else if (type == TYPE_BRK_PANEL) { // breaker panel
		obj.flags ^= RO_FLAG_OPEN; // toggle open/close
		interior->room_geom->expand_object(obj, *this);
		play_open_close_sound(obj, sound_origin);
		sound_scale      = 0.6;
		update_draw_data = 1;
	}
	else if (type == TYPE_ATTIC_DOOR) {
		gen_sound_thread_safe_at_player(SOUND_SLIDING, 1.0); // better sound?
		obj.flags       ^= RO_FLAG_OPEN; // open/close
		sound_scale      = 0.5;
		update_draw_data = 1;
		interior->attic_access_open ^= 1;
		// toggle the attic light as well
		auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

		for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
			if (i->type != TYPE_LIGHT || !i->in_attic()) continue; // not attic light
			if (i->is_lit() != obj.is_open()) {toggle_light_object(*i, sound_origin);}
		}
	}
	else if (type == TYPE_LAVALAMP) {
		obj.flags       ^= RO_FLAG_LIT; // toggle lit
		update_draw_data = 1;
		gen_sound_thread_safe(SOUND_CLICK, local_center, 0.4);
	}
	else if (type == TYPE_FISHTANK) {
		obj.flags       ^= RO_FLAG_LIT; // toggle the light on the lid; no draw data update
		gen_sound_thread_safe(SOUND_CLICK, local_center, 0.5);
	}
	else if (type == TYPE_WFOUNTAIN) {
		refill_thirst();
		gen_sound_thread_safe(SOUND_GULP, local_center, 0.5);
		sound_scale = 0.1; // very little sound
	}
	else if (type == TYPE_FALSE_DOOR) { // locked, can't open
		print_text_onscreen("Door is locked", RED, 1.0, 2.0*TICKS_PER_SECOND, 0);
		gen_sound_thread_safe_at_player(SOUND_CLICK, 1.0, 0.6);
		return 0;
	}
	else if (type == TYPE_SHELFRACK) { // expand shelfrack
		interior->room_geom->expand_object(obj, *this);
	}
	else if (type == TYPE_TOWEL_DISP) { // paper towel dispenser
		// take a paper towel? but that would be for the take key rather than interact key; should taking a paper towel dispenser allow dropping paper towels?
	}
	else if (type == TYPE_HAND_DRYER) { // hand dryer
		gen_sound_thread_safe(SOUND_HAND_DRYER, local_center, 1.0, 1.0, 1.0, 1); // skip_if_already_playing=1
		sound_scale = 0.5;
	}
	else if (type == TYPE_PUNCH_BAG) {
		assert(obj.item_flags < interior->room_geom->punching_bags.size());
		interior->room_geom->punching_bags[obj.item_flags].apply_force(1.0*vector3d(int_dir.x, int_dir.y, 0.0));
		gen_sound_thread_safe_at_player(SOUND_KICK_BALL, 1.0, 0.8);
	}
	else if (type == TYPE_ALARM_CLK) {
		set_alarm_clock(obj_ix);
		sound_scale = 0.25;
	}
	else if (is_ball_type(type)) { // push the ball
		assert(obj.has_dstate());
		interior->room_geom->get_dstate(obj).velocity += 0.5*KICK_VELOCITY*vector3d(int_dir.x, int_dir.y, 0.0);
		make_object_dynamic(obj, *interior);
	}
	else if (obj.is_parked_car()) {
		gen_sound_thread_safe_at_player(SOUND_GLASS);
		register_broken_object(obj);
		add_broken_glass_to_floor(int_pos, 0.8*CAMERA_RADIUS);
		assert(!obj.is_broken());
		obj.flags  |= RO_FLAG_BROKEN;
		sound_scale = 1.0; // loud sound, but no update of draw data
		interior->room_geom->modified_by_player = 1;
	}
	else { // unhandled type
		cout << "Unhandled interact of object type " << int(type) << endl;
		assert(0);
	}
	if (update_draw_data) {interior->room_geom->update_draw_state_for_room_object(obj, *this, 0);}
	if (sound_scale > 0.0) {register_building_sound(sound_origin, sound_scale);}
	if (type == TYPE_BOX) {add_box_contents(obj);} // must be done last to avoid reference invalidation
	return 1;
}

bool building_t::adjust_blinds_state(unsigned obj_ix) {
	auto &obj(get_room_object_by_index(obj_ix));

	if (obj.is_hanging()) { // hanging horizontal blinds
		float const floor_spacing(get_window_vspace()), window_v_border(0.94*get_window_v_border()); // border_mult=0.94 to account for the frame
		float const window_height(floor_spacing*(1.0 - 2.0*window_v_border)), blinds_height(obj.dz());
		assert(window_height > 0.0);
		bool const mostly_open(blinds_height < 0.5*window_height);
		if (mostly_open) {obj.z1() = obj.z2() - floor_spacing*(1.0 - window_v_border) + 0.05*floor_spacing;} // close the blinds fully
		else             {obj.z1() = obj.z2() - (1.8*get_wall_thickness() + 0.05*floor_spacing);} // open the blinds
		// set new thickness (matches building_t::add_window_blinds())
		obj.d[obj.dim][!obj.dir] = obj.d[obj.dim][obj.dir] + (mostly_open ? 0.0927 : 0.227)*get_wall_thickness()*(obj.dir ? -1.0 : 1.0);
	}
	else { // vertical blinds - in pairs
		assert(obj.flags & (RO_FLAG_ADJ_LO | RO_FLAG_ADJ_HI)); // should have had one of these flags set
		bool const move_dir(obj.flags & RO_FLAG_ADJ_HI);
		unsigned other_blinds_ix(0);

		if (move_dir) { // this is the left side blind, the other side is to the right in the next slot
			other_blinds_ix = obj_ix + 1;
		}
		else { // this is the right side blind, the other side is to the left in the previous slot
			assert(obj_ix > 0);
			other_blinds_ix = obj_ix - 1;
		}
		auto &other_blinds(get_room_object_by_index(other_blinds_ix));
		if (other_blinds.type != TYPE_BLINDS) {assert(0); return 0;} // was taken, etc.
		float const fixed_end(obj.d[!obj.dim][!move_dir]), width(obj.get_width());
		float const window_center(0.5f*(fixed_end + other_blinds.d[!obj.dim][move_dir])); // center of the span of the pair of left/right blinds
		bool const mostly_open(width < 0.5*fabs(fixed_end - window_center));
		float &move_edge(obj.d[!obj.dim][move_dir]);
		if (mostly_open) {move_edge = window_center;} // close the blinds fully
		else             {move_edge = 0.25*window_center + 0.75*fixed_end;} // open the blinds
	}
	assert(obj.is_strictly_normalized());
	register_blinds_state_change();
	return 1;
}

void building_t::toggle_door_state(unsigned door_ix, bool player_in_this_building, bool by_player, point const &actor_pos) { // called by the player or AI
	assert(interior);
	door_t &door(interior->get_door(door_ix));
	bool const update_indir(by_player && enable_building_indir_lighting());
	static vector<unsigned> light_ids;

	// update indir lighting state if needed; for now this is only for player actions to avoid thread safety issues and too many updates;
	// only have to register geom change if the light is on the same floor as the player, but this should always be true if the player just closed this door
	if (update_indir) {
		get_lights_near_door(door_ix, light_ids, 1); // lit_only=1; what about windows?
		if (light_ids.size() > 2) {light_ids.clear();} // only update for 1-2 lights to avoid too much frame time from retail, parking garage, backrooms, etc.
		for (unsigned lix : light_ids) {register_indir_lighting_state_change(lix, 1, 0, 1);} // remove; is_door_change=1, is_obj_move=0, remove_only=1
	}
	door.toggle_open_state(/*by_player*/player_in_this_building); // allow partial open/animated door if player is in this building
	// we changed the door state, but navigation should adapt to this, except for doors on stairs (which are special)
	if ( door.on_stairs) {invalidate_nav_graph();} // any in-progress paths may have people walking to and stopping at closed/locked doors
	if (!door.get_for_closet()) {interior->door_state_updated = 1;} // required for AI navigation logic to adjust to this change; what about backrooms doors?
	if (has_room_geom()) {interior->room_geom->invalidate_door_geom();} // need to recreate doors VBO
	check_for_water_splash(cube_bot_center(door), 2.0); // big splash

	if (player_in_this_building || by_player) { // is it really safe to call this from the AI thread?
		register_reflection_update();
		point door_center(door.xc(), door.yc(), actor_pos.z);
		// if door was opened or is fully closed play a sound; otherwise, play the close sound later when fully closed
		if (door.open || door.open_amt == 0.0) {play_door_open_close_sound(door_center, door.open, 1.0, 1.0, door.type);}
		
		if (by_player) {
			// bias the sound slightly toward the side of the door the player is on to force a zombie to go through the doorway to get there,
			// rather than targeting the exact center of the doorway and possibly clipping through the wall (for example, if in a hallway)
			door_center[door.dim] += get_wall_thickness()*((door_center[door.dim] < actor_pos[door.dim]) ? 1.0 : -1.0);
			register_building_sound(door_center, 0.5);
		}
	}
	handle_items_intersecting_closed_door(door); // check if we need to move any objects out of the way
	
	if (door.open) { // was closed and now open
		notify_door_fully_closed_state(door);
		cube_t door_exp(door);
		door_exp.expand_in_dim(door.dim, 0.6*get_wall_thickness()); // make sure decals are included
		remove_paint_in_cube(door_exp, 1); // remove any paint/markers/bullet holes that was over the closed door; inc_bullet_holes=1
	}
	if (update_indir) { // after toggling closet open flag, etc.
		register_indir_lighting_geom_change(1); // rebuild_bvh=1
		for (unsigned lix : light_ids) {register_indir_lighting_state_change(lix, 1, 0, 0);} // remove; is_door_change=1, is_obj_move=0, remove_only=0
	}
}
void building_t::notify_door_fully_closed_state(door_t const &door) {
	if (door.obj_ix < 0)  return; // no associated object
	if (!has_room_geom()) return; // error?
	room_object_t &obj(get_room_object_by_index(door.obj_ix));
	
	if (obj.type == TYPE_CLOSET) { // this was a closet door
		if (door.open) {obj.flags |= RO_FLAG_OPEN;} else {obj.flags &= ~RO_FLAG_OPEN;}
		if (door.open) {interior->room_geom->expand_object(obj, *this);} // expand any boxes so that the player can pick them up
	}
}
void building_t::handle_items_intersecting_closed_door(door_t const &door) {
	if (door.open || door.open_amt > 0.0) return; // not fully closed or about to open
	if (!has_room_geom()) return;
	cube_t const door_bcube(door.get_true_bcube());

	for (room_object_t &obj : interior->room_geom->expanded_objs) { // currently only expanded objects such as books
		if (!obj.intersects(door_bcube)) continue;
		bool const move_dir(!door.open_dir); // door pushes object out
		float const move_dist(door_bcube.d[door.dim][move_dir] - obj.d[door.dim][!move_dir]);
		obj.translate_dim(door.dim, move_dist);
		interior->room_geom->invalidate_draw_data_for_obj(obj);
		point const center(obj.get_cube_center());

		for (unsigned i = 0; i < 2; ++i) { // maybe re-assign object to a new room on one side of the door
			if (get_room(door.conn_room[i]).contains_pt(center)) {obj.room_id = door.conn_room[i]; break;}
		}
	} // for obj
}

cube_t door_base_t::get_open_door_bcube_for_room(cube_t const &room) const {
	bool const dir(get_check_dirs());
	cube_t bcube(get_true_bcube());
	if (door_opens_inward(*this, room)) {bcube.d[!dim][dir] += (dir ? 1.0 : -1.0)*get_width();} // include door fully open position
	return bcube;
}
unsigned door_base_t::get_conn_room(unsigned room_id) const {
	assert(!no_room_conn());
	if (room_id == conn_room[0]) return conn_room[1];
	if (room_id == conn_room[1]) return conn_room[0];
	cout << TXT(room_id) << TXT(conn_room[0]) << TXT(conn_room[1]) << TXT(str()) << endl;
	assert(0); // invalid room
	return room_id;
}

unsigned wall_seg_t::get_conn_room(unsigned room_id) const {
	if (room_id == room_ix) return conn_room_ix;
	if (room_id == conn_room_ix) return room_ix;
	assert(0); // invalid room
	return room_id;
}

bool door_t::check_key_mask_unlocks(unsigned key_mask) const {
	if (!is_closed_and_locked()) return 1;
	if (key_mask == 0)           return 0; // no key
	if (is_locked_unlockable())  return 0;
	if (!is_padlocked())         return 1; // any key color opens a non-padlocked door
	return (key_mask & (1 << get_padlock_color_ix())); // only a key matching the padlock color unlocks a padlocked door
}
void door_t::toggle_open_state(bool allow_partial_open) {
	open ^= 1;
	if (!allow_partial_open || on_stairs) {make_fully_open_or_closed();} // update open_amt immediately if needed
}
bool door_t::next_frame() { // returns true if state changed
	if (!is_partially_open()) return 0;
	open_amt += (open ? 1.0 : -(get_auto_close() ? 0.1 : 1.0))*4.0*(fticks/TICKS_PER_SECOND); // 0.25s to open/close; auto closing doors close slowly
	open_amt  = CLIP_TO_01(open_amt);
	return 1;
}

bool store_doorway_t::press_button(bool up_dir) { // returns true if state changed
	if (locked)                           return 0; // button has no effect
	if (uint8_t(up_dir) == move_dir)      return 0; // already moving in this dir
	if (open_amt == (up_dir ? 1.0 : 0.0)) return 0; // already fully open or closed
	move_dir = uint8_t(up_dir);
	return 1;
}
int store_doorway_t::next_frame() { // returns true if gate moved
	if (move_dir == 2) return 0; // not moving
	open_amt += (move_dir ? 1.0 : -1.0)*0.5*fticks/TICKS_PER_SECOND; // 2s for full movement

	if (open_amt <= 0.0) { // fully closed
		open_amt = 0.0;
		move_dir = 2;
		closed   = 1;
		return 2;
	}
	if (open_amt >= 1.0) { // fully open
		open_amt = 1.0;
		move_dir = 2;
		closed   = 0;
		return 3;
	}
	closed = ((get_gate_z1() - z1()) < 1.2*get_bldg_player_height()); // closed if player can't fit under
	return 1; // partially open
}

void building_t::doors_next_frame(point const &player_pos) { // player_pos is in building space
	if (!has_room_geom()) return;
	bool updated(0);
	float dmin_sq(0.0);
	interior->last_active_door_ix = -1;

	for (auto d = interior->doors.begin(); d != interior->doors.end(); ++d) {
		if (d->get_auto_close() && d->open_amt > 0.0) { // handle auto closing
			cube_t open_area(*d);
			open_area.expand_in_dim(d->dim, 0.5*d->get_width()); // expand halfway (for the non-opening side)
			open_area.union_with_cube(d->get_open_door_path_bcube()); // include the path of the door
			bool is_blocked(open_area.contains_pt_exp_xy_only(player_pos, get_scaled_player_radius())); // check if blocked by player
			
			if (!is_blocked) { // check building AI people blocking the door
				for (person_t const &person : interior->people) {
					if (open_area.contains_pt_exp_xy_only(person.pos, person.radius)) {is_blocked = 1; break;}
				}
			}
			if (is_blocked) {d->open = 1;} // push open
			else if (d->open_amt == 1.0) {toggle_door_state((d - interior->doors.begin()), 1, 1, d->get_cube_center());} // auto close
		}
		if (!d->next_frame()) continue;
		handle_items_intersecting_closed_door(*d);
		
		if (!d->open && d->open_amt == 0.0) { // door closes fully
			play_door_open_close_sound(point(d->xc(), d->yc(), camera_pos.z), 0, 1.0, 1.0, d->type); // play close sound at player z; open=0
			notify_door_fully_closed_state(*d);
		}
		float const dsq(d->closest_pt_dist_sq(player_pos));
		if (!updated || dsq < dmin_sq) {interior->last_active_door_ix = (d - interior->doors.begin()); dmin_sq = dsq;} // closest to the player
		updated = 1;
	} // for d
	if (updated && sqrt(dmin_sq) < 20.0*get_window_vspace()) {register_reflection_update();} // update reflections for moving doors within the reflection bcube area

	if (interior->door_state_updated && has_mall()) { // check mall store gates
		for (store_doorway_t &d : interior->mall_info->store_doorways) {
			int const moved(d.next_frame());
			updated |= bool(moved);
			if (moved > 1) {gen_sound_thread_safe(SOUND_METAL_DOOR, local_to_camera_space(d.get_cube_center()), 1.0);} // fully open or closed
		}
	}
	if (updated) {interior->room_geom->invalidate_door_geom();} // need to recreate doors VBO
}

point building_t::local_to_camera_space(point const &pos) const {
	point pos_rot(pos);
	if (is_rotated()) {do_xy_rotate(bcube.get_cube_center(), pos_rot);}
	return (pos_rot + get_camera_coord_space_xlate()); // convert to camera space
}

void building_t::play_door_open_close_sound(point const &pos, bool open, float gain, float pitch, unsigned door_type) const {
	unsigned sound_ix(0);
	if (door_type == DOOR_TYPE_BARS || door_type == DOOR_TYPE_JAIL) {sound_ix = SOUND_METAL_DOOR;}
	else if (door_type == DOOR_TYPE_METAL) {sound_ix = SOUND_OBJ_FALL;}
	else {sound_ix = (open ? SOUND_DOOR_OPEN : SOUND_DOOR_CLOSE);} // wood
	gen_sound_thread_safe(sound_ix, local_to_camera_space(pos), gain, pitch);
}
// called for both player and AI actions
void building_t::play_open_close_sound(room_object_t const &obj, point const &sound_origin) const {
	if (obj.is_small_closet() || obj.type == TYPE_STALL) {
		play_door_open_close_sound(sound_origin, obj.is_open(), 1.0, ((obj.type == TYPE_STALL) ? 2.0 : 1.0)); // higher pitch for stalls
	}
	else if (obj.type == TYPE_CLOSET   ) {gen_sound_thread_safe_at_player(SOUND_SLIDING);}
	else if (obj.type == TYPE_SHOWER   ) {gen_sound_thread_safe_at_player((obj.is_open() ? (unsigned)SOUND_DOOR_OPEN : (unsigned)SOUND_METAL_DOOR));}
	else if (obj.type == TYPE_MED_CAB  ) {play_door_open_close_sound(sound_origin, obj.is_open(), 0.4, 1.6);} // medicine cabinet
	else if (obj.type == TYPE_BRK_PANEL) {play_door_open_close_sound(sound_origin, obj.is_open(), 0.6, 1.8);} // breaker panel
	else {cout << "Invalid object type: " << int(obj.type) << endl; assert(0);} // not implemented
}

// dynamic objects: elevators and balls

bool apply_object_bounce(vector3d &velocity, vector3d const &cnorm, float hardness, bool on_floor) {
	float const vmag(velocity.mag()), elasticity(OBJ_ELASTICITY*hardness);
	if (vmag < TOLERANCE) return 0;
	vector3d v_ref;
	calc_reflection_angle(velocity/vmag, v_ref, cnorm);
	velocity = vmag*v_ref;
	if (on_floor && cnorm == plus_z) {velocity.z *= elasticity;} else {velocity *= elasticity;} // only attenuate velocity in Z for a floor collision
	return 1;
}
void apply_object_bounce_with_sound(building_t const &building, vector3d &velocity, vector3d const &cnorm, point const &pos, float hardness, bool on_floor) {
	if (!apply_object_bounce(velocity, cnorm, hardness, on_floor)) return;
	float const bounce_volume(min(1.0f, ((cnorm == plus_z) ? 0.5f : 1.0f)*velocity.mag()/KICK_VELOCITY)); // relative to kick velocity; lower if vertical/floor coll

	if (bounce_volume > 0.25) { // apply bounce sound
		if (bounce_volume > 0.5) {
			if (bounce_volume > 0.7 && building.check_for_water_splash(pos, 0.75*bounce_volume, 0, 1)) return; // handled as splash; full_room_height=0, draw_splash=1
			gen_sound_thread_safe(SOUND_KICK_BALL, building.local_to_camera_space(pos), 0.75*bounce_volume*bounce_volume);
		}
		register_building_sound(pos, 0.7*bounce_volume);
	}
}
void apply_floor_vel_thresh(vector3d &velocity, vector3d const &cnorm) {
	if (cnorm == plus_z) { // collision with the floor or the top surface of something
		if (fabs(velocity.z) < 0.25*OBJ_GRAVITY*fticks) {velocity.z = 0.0;} // zero velocity z component if near zero to reduce instability
	}
}

bool check_ball_kick(room_object_t &ball, vector3d &velocity, point &new_center, point const &p_pos, float pz1, float pz2, float pradius) {
	if (ball.z2() < pz1 || ball.z1() > pz2) return 0; // no collision
	point const center(ball.get_cube_center()), ppos(p_pos.x, p_pos.y, center.z); // use zval of object (Z range was checked earlier)
	float const r_sum(ball.get_radius() + pradius);
	if (!dist_xy_less_than(ppos, center, r_sum)) return 0; // no collision
	vector3d const dir((center - ppos).get_norm());
	new_center = (center + (1.05*r_sum - p2p_dist_xy(ppos, center))*dir); // move so that it no longer collides with a bit of tolerance
	velocity.x = KICK_VELOCITY*dir.x; velocity.y = KICK_VELOCITY*dir.y; // keep existing velocity.z
	return 1;
}

void apply_building_gravity(float &vz, float dt_ticks) {
	vz -= OBJ_GRAVITY*dt_ticks; // apply gravitational acceleration
	max_eq(vz, -TERM_VELOCITY);
}
bool is_on_floor(point const &pt, building_interior_t const &interior) {
	for (cube_t const &f : interior.floors) {
		if (f.contains_pt(pt)) return 1;
	}
	for (cube_t const &f : interior.room_geom->glass_floors) {
		if (f.contains_pt(pt)) return 1;
	}
	return 0;
}

void building_t::run_dynamic_obj_update(vect_room_object_t::iterator obj_it, point const &player_pos, float player_z1, bool player_is_moving) {
	room_object_t &obj(*obj_it);
	bool const was_dynamic(obj.is_dynamic());
	if (obj.type == TYPE_SHELL_CASE && !was_dynamic) return;
	assert(obj.has_dstate());
	room_obj_dstate_t &dstate(interior->room_geom->get_dstate(obj));
	vector3d &velocity(dstate.velocity);

	if (obj.type == TYPE_POOL_BALL && was_dynamic) {
		room_object_t const &pool_table(get_room_object_by_index(obj.state_flags));

		if (pool_table.type == TYPE_POOL_TABLE && pool_table.contains_pt(cube_bot_center(obj))) { // ball on pool table
			if (velocity.x == 0.0 && velocity.y == 0.0) {velocity.z = 0.0;} // if not moving in XY, set v.z to zero (for balls dropped onto the table)

			if (velocity.z == 0.0) { // check if moving on the pool table in the XY plane
				update_pool_table(obj);
				return;
			}
		}
	}
	float const fc_thick(get_fc_thickness()), radius(obj.get_radius()), fticks_stable(min(fticks, 1.0f)); // cap to 1/40s to improve stability
	point const center(obj.get_cube_center());
	point new_center(center);
	vector3d cnorm;
	int obj_ix(-1);
	float hardness(0.0);
	bool on_floor(0), had_coll(0);

	if (obj.type == TYPE_SHELL_CASE) {
		apply_building_gravity(velocity.z, fticks_stable);
		vector3d const delta(velocity*fticks_stable);
		unsigned const num_steps2(max(1U, unsigned(delta.mag()/radius))); // don't move more than radius
		float const step_len(1.0/num_steps2);
		new_center += delta;

		for (unsigned n = 0; n < num_steps2 && !had_coll; ++n) {
			new_center = center + ((n+1)*step_len)*delta;
			had_coll   = interior->check_sphere_coll(*this, new_center, center, radius, obj_it, cnorm, hardness, obj_ix, 0); // is_ball=0
		}
		point const prev_new_center(new_center);

		if (move_sphere_to_valid_part(new_center, center, radius) && new_center != prev_new_center) { // collision with exterior wall
			cnorm    = (new_center - prev_new_center).get_norm();
			hardness = 1.0;
			had_coll = 1;
		}
		if (had_coll && apply_object_bounce(velocity, cnorm, 0.75*hardness, on_floor) && hardness > 0.9) { // 75% bouncy
			gen_sound_thread_safe(SOUND_SHELLC, local_to_camera_space(new_center), hardness);
		}
		obj.translate(new_center - center);
		int const new_room_id(get_room_containing_pt(new_center));
		if (new_room_id >= 0) {obj.room_id = new_room_id;} // is this needed?

		if (had_coll && velocity.mag_sq() < 8.0*MIN_VELOCITY_SQ) { // stopped, and just collided (not at top of bounce arc)
			velocity.z = 0.0; // stopped
			obj_dynamic_to_static(obj, *interior);
		}
		else { // moving
			interior->update_dynamic_draw_data();
			apply_roll_to_matrix(dstate.rot_matrix, new_center, center, plus_z, radius, 0.01, 0.2); // on_floor=0
		}
		return;
	}
	room_object_t &ball(obj);
	assert(is_ball_type(ball.type)); // some type of ball
	float const player_radius(get_scaled_player_radius()), player_z2(player_pos.z);
	ball_type_t const &bt(ball.get_ball_type());
	bool const is_moving_fast(velocity.mag() > 0.5*KICK_VELOCITY), can_kick(bt.can_kick && !ball.no_coll());
	bool kicked(0);

	// check the player, but not if they're looking directly at the ball; assume in that case they intend to pick it up instead
	if (can_kick && camera_surf_collide && player_is_moving && !player_wait_respawn && dot_product_ptv(cview_dir, new_center, player_pos) < 0.9*p2p_dist(new_center, player_pos)) {
		kicked |= check_ball_kick(ball, velocity, new_center, player_pos, player_z1, player_z2, player_radius);
	}
	for (auto p = interior->people.begin(); p != interior->people.end(); ++p) { // check building AI people
		if (is_moving_fast) { // treat collision as a bounce
			vector3d cnorm;

			if (sphere_cube_int_update_pos(new_center, radius, p->get_bcube(), center, 0, &cnorm)) {
				register_person_hit((p - interior->people.begin()), ball, velocity);
				apply_object_bounce_with_sound(*this, velocity, cnorm, new_center, 0.75, on_floor); // hardness=0.75
			}
		}
		else if (can_kick) { // treat collision as a kick
			kicked |= check_ball_kick(ball, velocity, new_center, p->pos, p->get_z1(), p->get_z2(), 0.6*p->get_hwidth());
		}
	} // for p
	if (kicked) {
		static float last_sound_tfticks(0);
		static point last_sound_pt;
		ball.flags |= RO_FLAG_DYNAMIC; // make it dynamic

		if ((tfticks - last_sound_tfticks) > 1.0*TICKS_PER_SECOND && !dist_less_than(new_center, last_sound_pt, radius)) { // play at most once per second
			check_for_water_splash(new_center, 1.5); // check for splash, but also play kick sound; will be extra loud
			gen_sound_thread_safe(SOUND_KICK_BALL, local_to_camera_space(new_center), 0.5);
			register_building_sound(new_center, 0.75);
			last_sound_tfticks = tfticks;
			last_sound_pt      = new_center;
		}
	}
	else if (was_dynamic) { // not colliding, but is moving
		float const max_timestep(0.1); // in ticks (40 per second)
		unsigned const num_steps(max(1, round_fp(fticks_stable/max_timestep)));
		float const step_sz(fticks_stable/num_steps);

		for (unsigned step = 0; step < num_steps; ++step) {
			point const test_pt(new_center.x, new_center.y, (new_center.z - radius - 0.1*fc_thick));
			on_floor = is_on_floor(test_pt, *interior);

			if (on_floor) { // moving on the floor, apply surface friction
				velocity *= (1.0f - min(1.0f, bt.friction*OBJ_DECELERATE*step_sz));
				if (velocity.mag_sq() < MIN_VELOCITY_SQ) {velocity = zero_vector;} // zero velocity if stopped
			}
			else { // in the air - apply gravity
				apply_building_gravity(velocity.z, step_sz);
			}
			if (velocity == zero_vector) { // stopped
				obj_dynamic_to_static(ball, *interior);
				break; // done
			}
			new_center += velocity*step_sz; // move based on velocity
		} // for step
		if (velocity.xy_mag_sq() < 0.1*MIN_VELOCITY_SQ && fabs(velocity.z) < 5.0*MIN_VELOCITY) {velocity = zero_vector;} // reduce vertical jitter for stopped balls
	}
	if (new_center == center) return; // not moving, done
	// check for collisions and move to new location
	vector3d const delta(new_center - center);
	unsigned const num_steps2(max(1U, unsigned(delta.mag()/radius))); // don't move more than radius
	float const step_len(1.0/num_steps2);

	for (unsigned n = 0; n < num_steps2 && !had_coll; ++n) {
		new_center = center + ((n+1)*step_len)*delta;
		had_coll   = interior->check_sphere_coll(*this, new_center, center, radius, obj_it, cnorm, hardness, obj_ix, 1); // is_ball=1
	}
	if (had_coll) {
		hardness *= bt.elastic;
		apply_floor_vel_thresh(velocity, cnorm);
		apply_object_bounce_with_sound(*this, velocity, cnorm, new_center, hardness, on_floor);

		if (obj_ix >= 0) { // collided with a room object
			auto &obj(get_room_object_by_index(obj_ix));
			bool handled(0);

			// break the glass if not already broken; should windows get broken as well?
			if (bt.breaks_glass && velocity.mag() > 2.0*MIN_VELOCITY && !obj.is_broken()) {
				if (maybe_break_room_object(obj, new_center, cnorm, radius, obj_ix)) {
					if (obj.is_mirror()) {register_achievement("7 Years of Bad Luck");}
					else if (obj.is_tv_or_monitor() && obj.is_powered()/*!(obj.obj_id & 1)*/) { // only if turned on?
						unsigned const obj_id(obj_it - interior->room_geom->objs.begin());
						interior->room_geom->particle_manager.add_for_obj(ball, 0.06*radius, obj.get_dir(), 1.0*KICK_VELOCITY, 50, 60, PART_EFFECT_SPARK, obj_id);
					}
					handled = 1;
				}
			}
			if (obj.type == TYPE_PICTURE || obj.is_tv_or_monitor() || obj.type == TYPE_BUTTON || obj.type == TYPE_SWITCH ||
				obj.type == TYPE_BREAKER || (obj.type == TYPE_OFF_CHAIR && obj.rotates()))
			{
				if (!handled) {interact_with_object(obj_ix, new_center, new_center, velocity.get_norm());}
			}
		}
	}
	point const prev_new_center(new_center);

	if (move_sphere_to_valid_part(new_center, center, radius) && new_center != prev_new_center) { // collision with exterior wall
		apply_object_bounce_with_sound(*this, velocity, (new_center - prev_new_center).get_norm(), new_center, 1.0, on_floor); // hardness=1.0
		// add crack if collides with a window?
	}
	if (new_center != center) { // is moving
		interior->update_dynamic_draw_data();

		if (has_water()) { // check for water collisions
			float const ceil_zval(get_bcube_z1_inc_ext_basement() + get_floor_for_zval(new_center.z)*get_window_vspace() + get_floor_ceil_gap());
			float const prev_zval(new_center.z);

			if (set_float_height(new_center, radius, ceil_zval, bt.density)) {
				float const target_zval(new_center.z);
				min_eq(new_center.z, (prev_zval + 1.0f*OBJ_GRAVITY*fticks_stable)); // limit max float velocity based on negative gravity
				velocity *= (1.0f - min(1.0f, 25.0f*OBJ_DECELERATE*fticks_stable)); // apply water dampening
				if (point_in_water_area(new_center)) {velocity.z = 0.0;} // remove vertical velocity component if center is underwater

				if (new_center.z == target_zval && velocity.mag_sq() < MIN_VELOCITY_SQ) { // zero velocity if stopped and no longer rising
					velocity = zero_vector;
					obj_dynamic_to_static(ball, *interior);
				}
				static float last_splash_time(0.0);

				if ((tfticks - last_splash_time) > 0.5*TICKS_PER_SECOND) { // at most once every 0.5s
					bool const draw_splash(prev_zval-radius <= interior->water_zval && center.z-radius > interior->water_zval); // check if prev above the water line
					float const splash_size(0.75*sqrt(bt.weight));
					check_for_water_splash(new_center, splash_size, 1, draw_splash); // full_room_height=1
					last_splash_time = tfticks;
				}
				on_floor = 0; // not rolling on the floor
			}
			else if (point_in_water_area((new_center - radius*plus_z), 0)) { // check bottom point
				velocity *= (1.0f - min(1.0f, 10.0f*OBJ_DECELERATE*fticks_stable)); // apply (lower) water dampening
			}
		}
		apply_roll_to_matrix(dstate.rot_matrix, new_center, center, plus_z, radius, (on_floor ? 0.0 : 0.01), (on_floor ? 1.0 : 0.2));
		ball.translate(new_center - center);
		room_object_t squish_obj(ball);
		squish_obj.expand_by_xy(0.5*radius); // increase the radius to account for spiders and roaches being pushed out of the way of moving balls
		maybe_squish_animals(squish_obj, player_pos);
		int const new_room_id(get_room_containing_pt(new_center));
		if (new_room_id >= 0) {ball.room_id = new_room_id;} // needed for light_amt recompute when toggling lights; should we always recompute light_amt on room change?
		if (!was_dynamic) {interior->room_geom->invalidate_small_geom();} // static => dynamic transition, need to remove from static object vertex data
	}
	// check for collision with closed door separating the adjacent building at the end of the connecting room
	building_t *const cont_bldg(get_bldg_containing_pt(new_center));

	if (cont_bldg != nullptr && cont_bldg != this) { // switched buildings
		if (cont_bldg->interior->room_geom->add_room_object(ball, *this, 1, velocity)) {ball.remove();} // move ball from this to other_bldg
	}
}

bool building_t::break_room_object(room_object_t &obj, unsigned obj_ix, float hit_zval) {
	// not breakable: checked by caller
	if (obj.is_broken()) return 0; // already broken
	// capture value before breaking; if the player then takes this object, damage will be higher, but we can attribute this to making a mess of broken glass
	register_broken_object(obj);
	obj.flags |= RO_FLAG_BROKEN;
	point const sound_origin(obj.xc(), obj.yc(), hit_zval); // generate sound from the hit height
	gen_sound_thread_safe(SOUND_GLASS, local_to_camera_space(sound_origin), 0.7);
	register_building_sound(sound_origin, 0.7);
	interior->room_geom->update_draw_state_for_room_object(obj, *this, 0);

	// only dresser mirrors leave broken glass; TV and monitor screens have an outer film that holds in the glass;
	// medicine cabinet mirrors and office bathroom mirrors have sinks below them rather than a flat surface for the glass to rest on
	if (obj.type == TYPE_DRESS_MIR && obj_ix >= 2) { // create broken glass
		room_object_t const &dresser(get_room_object_by_index(obj_ix - 2)); // should be dresser, blocker, mirror

		if (dresser.type == TYPE_DRESSER) { // should always be true
			static rand_gen_t rgen;
			float const glass_radius(0.45*dresser.get_depth());
			point glass_pos(cube_top_center(dresser));
			glass_pos.z += 0.005*dresser.dz(); // slightly above
			add_broken_glass_decal(glass_pos, glass_radius, rgen);
		}
	}
	return 1;
}
bool building_t::maybe_break_room_object(room_object_t &obj, point const &hit_pos, vector3d const &hit_dir, float obj_radius, unsigned obj_ix, float min_dp) {
	if (!obj.is_tv_or_monitor() && !(obj.is_mirror() && !obj.is_open())) return 0; // not breakable
	if (obj.is_broken()) return 0; // already broken
	if (dot_product(hit_dir, obj.get_dir()) < min_dp) return 0; // didn't hit the front side of the screen or mirror
	point front_center(obj.get_cube_center());
	front_center[obj.dim] = obj.d[obj.dim][obj.dir];
	if (!dist_less_than(hit_pos, front_center, (obj_radius + 0.5*obj.get_length() + 0.2*obj.dz()))) return 0; // not near the screen or mirror center
	return break_room_object(obj, obj_ix, hit_pos.z);
}

void rotate_vector_xy(vector3d &v, float theta) {
	float const cos_theta(cos(theta)), sin_theta(sin(theta));
	v.assign((v.x*cos_theta - v.y*sin_theta), (v.x*sin_theta + v.y*cos_theta), v.z);
}
void get_pool_table_pockets(room_object_t const &table, cube_t pockets[6]) {
	bool const dim(table.dim);
	float const width(table.get_width());
	cube_t outer(table), inner_s(table), inner_c(table); // get_pool_table_top_surface() uses -0.12
	outer.expand_by_xy(-0.06*width);
	inner_s.expand_by_xy(-0.15*width); // slightly smaller
	inner_c.expand_by_xy(-0.17*width); // slightly larger
	float const side_pocket_sz(outer.x2() - inner_s.x2()); // same width along all sides

	for (unsigned d = 0; d < 2; ++d) { // {left, right} in !dim
		for (unsigned e = 0; e < 3; ++e) { // {far, end, middle} in dim
			cube_t pocket(outer);

			if (e < 2) { // corner pocket
				pocket.d[!dim][!d] = inner_c.d[!dim][d];
				pocket.d[ dim][!e] = inner_c.d[ dim][e];
			}
			else { // side pocket
				pocket.d[!dim][!d] = inner_s.d[!dim][d];
				set_wall_width(pocket, table.get_center_dim(dim), 0.5*side_pocket_sz, dim);
			}
			pockets[3*d + e] = pocket;
		} // for e
	} // for d
}

void update_ball_pos(room_object_t &ball, room_obj_dstate_t &dstate, building_interior_t &interior, point const &old_pos, point const &new_pos) {
	if (new_pos == old_pos) return; // no change in pos
	apply_roll_to_matrix(dstate.rot_matrix, new_pos, old_pos, plus_z, ball.get_radius());
	ball.translate(new_pos - old_pos);
	interior.update_dynamic_draw_data();
}
void building_t::update_pool_table(room_object_t &ball) {
	float const radius(ball.get_radius());
	room_object_t const &table(interior->room_geom->objs[ball.state_flags]);
	cube_t play_area(get_pool_table_top_surface(table));
	// update velocity
	float const fticks_stable(min(fticks, 1.0f)); // cap to 1/40s to improve stability
	room_obj_dstate_t &dstate(interior->room_geom->get_dstate(ball));
	vector3d &velocity(dstate.velocity);
	point const old_pos(ball.get_cube_center());
	cube_t pockets[6];
	get_pool_table_pockets(table, pockets);

	if (ball.taken_level == 1) { // moving toward a pocket
		for (unsigned p = 0; p < 6; ++p) {
			cube_t const &pocket(pockets[p]);
			if (!pocket.contains_pt_xy(old_pos)) continue; // wrong pocket
			point const center(pocket.xc(), pocket.yc(), old_pos.z);
			float const move_dist(fticks_stable*velocity.mag());
			point new_pos;
			
			if (dist_less_than(old_pos, center, move_dist)) { // reached the center of the hole
				new_pos = center;
				ball.taken_level = 2;
				gen_sound_thread_safe(SOUND_KICK_BALL, local_to_camera_space(new_pos), 1.0, 2.5);
			}
			else {new_pos = old_pos + move_dist*(center - old_pos).get_norm();} // move toward the hole
			update_ball_pos(ball, dstate, *interior, old_pos, new_pos);
			break;
		} // for p
		return;
	}
	else if (ball.taken_level == 2) { // falling into a hole
		ball.translate_dim(2, -0.1*KICK_VELOCITY*fticks_stable); // constant downward velocity

		if (ball.z2() < play_area.z1()) { // fell below the surface of the table, remove it
			gen_sound_thread_safe(SOUND_KICK_BALL, local_to_camera_space(old_pos), 0.5, 2.5);
			obj_dynamic_to_static(ball, *interior);
			ball.remove();
		}
		else {interior->update_dynamic_draw_data();}
		return;
	}
	ball_type_t const &bt(ball.get_ball_type());
	velocity *= (1.0f - min(1.0f, bt.friction*OBJ_DECELERATE*fticks_stable)); // apply dampening
	float const vmag(velocity.mag());
	
	if (!ball.is_active() && vmag < 0.2*MIN_VELOCITY) { // zero velocity if stopped; skip if collided on the last iteration
		velocity = zero_vector;
		obj_dynamic_to_static(ball, *interior);
		return;
	}
	ball.flags &= ~RO_FLAG_IS_ACTIVE; // no longer active, unless collided with again
	// apply movement
	float const dmax(0.1*radius), dist(vmag*fticks_stable); // limit movement to 10% radius for stability
	unsigned const num_steps(max(1U, min(100U, unsigned(round_fp(dist/dmax)))));
	vector3d const step(velocity*fticks_stable/num_steps);
	// check for collisions
	vector3d const v_old(velocity);
	unsigned const balls_start(ball.state_flags + 1), balls_end(balls_start + 16); // 16 pool balls placed after the pool table
	auto &objs(interior->room_geom->objs);
	assert(balls_end <= objs.size());
	play_area.expand_by_xy(-radius);
	bool hit_ball(0), hit_table(0), in_pocket(0);
	point pos(old_pos), new_pos(pos);

	for (unsigned n = 0; n < num_steps; ++n) {
		new_pos += step; // move based on velocity

		// collision detection with balls; assumes masses are equal, which simplifies the math
		for (auto i = objs.begin()+balls_start; i != objs.begin()+balls_end; ++i) {
			if (i->obj_id == ball.obj_id)  continue; // skip ourself
			if (i->type != TYPE_POOL_BALL) continue; // ball was taken
			float const radius2(i->get_radius()), rsum(radius + radius2); // radius2 should be equal to radius
			point const pos2(i->get_cube_center());
			if (!dist_less_than(new_pos, pos2, rsum)) continue; // no collision
			// update velocities
			// https://www.101computing.net/elastic-collision-in-a-pool-game
			room_obj_dstate_t &dstate2(interior->room_geom->get_dstate(*i));
			vector3d &velocity2(dstate2.velocity);
			vector3d const delta(new_pos - pos);
			float const theta(atan2(delta.y, delta.x)); // rotate by theta so that v.x is parallel and v.y is perpendicular
			rotate_vector_xy(velocity , theta);
			rotate_vector_xy(velocity2, theta);
			swap(velocity.x, velocity2.x); // v1' = v1*(m1 - m2)/(m1 + m2) + v2*2*m2/(m1 + m2); for m1 == m2, v1' = v2
			rotate_vector_xy(velocity , -theta);
			rotate_vector_xy(velocity2, -theta);
			velocity *= 0.98; velocity2 *= 0.98; // 2% velocity reduction
			make_object_dynamic(*i, *interior);
			i->flags |= RO_FLAG_IS_ACTIVE; // mark active so that we move it the next frame, even if velocity is small
			new_pos   = pos; // simplest collision resolution is to move to the previous pos
			hit_ball  = 1;

			if (dist_less_than(new_pos, pos2, 1.01*rsum)) { // if still near colliding, move it away along the collision direction
				new_pos += (1.02*rsum - p2p_dist(new_pos, pos2))*(new_pos - pos2).get_norm();
			}
		} // for i
		// check for pockets before table edges
		for (unsigned p = 0; p < 6; ++p) {
			cube_t const &pocket(pockets[p]);
			if (!pocket.contains_pt_xy(new_pos)) continue;
			cube_t ball_bc; ball_bc.set_from_sphere(new_pos, radius);
			
			if (pocket.contains_cube_xy(ball_bc)) {
				in_pocket = 1;
				ball.taken_level = 1; // about to fall into the hole
				pool_ball_in_pocket(ball.item_flags);
			}
			play_area.expand_by_xy(radius); // expand play area to allow the ball to partially intersect the edges
			break;
		} // for p
		// collision detection with table edges
		if (!play_area.contains_pt_xy(new_pos)) {
			point const pre_clamp_pos(new_pos);
			play_area.clamp_pt_xy(new_pos);
			calc_reflection_angle(velocity, velocity, (new_pos - pre_clamp_pos).get_norm());
			velocity *= 0.96; // 4% velocity reduction
			hit_table = 1;
		}
		if (hit_ball || hit_table || in_pocket) break; // stop after a collision
		pos = new_pos;
	} // for n
	if (hit_ball || hit_table || in_pocket) {
		float const vscale(max(0.05f, 2.0f*(velocity - v_old).mag()/KICK_VELOCITY));
		float const gain (in_pocket ? 1.0 : (hit_ball ? 1.0 : 0.2)*vscale);
		float const pitch(in_pocket ? 2.5 : (hit_ball ? 5.0 : 1.5));
		gen_sound_thread_safe(SOUND_KICK_BALL, local_to_camera_space(new_pos), gain, pitch);
	}
	update_ball_pos(ball, dstate, *interior, old_pos, new_pos);
}

// return value: 0=no coll, 1=punching bag moves, 2=punching bag and player move
int punching_bag_t::collision(room_object_t const &pb, point const &p_last, point &pos, float radius, float eye_height, vector3d *cnorm) {
	cylinder_3dw cylin(pb.get_cylinder());
	cylin.p2.z += radius; // extend upward   by radius
	cylin.p1.z -= radius; // extend downward by radius
	point coll_pos(pos); // unused
	vector3d coll_norm; // unused
	if (!sphere_vert_cylin_intersect(coll_pos, radius, cylin, &coll_norm)) return 0; // no collision
	bool const hard_coll(sphere_vert_cylin_intersect(pos, 0.1*radius, cylin, cnorm)); // central cylinder stops the player
	vector3d D(point(pos.x, pos.y, pos.z+eye_height) - cube_top_center(pb)); // vector from player's head to anchor at top of cylinder
	float const d_h(D.xy_mag()), d_length(sqrt(d_h*d_h + D.z*D.z)), r_clear(cylin.r1 + radius);
	if (d_length < r_clear) return 0; // no collision
	float const alpha(asin(min(1.0f, (r_clear / d_length))));
	float const phi(atan2(d_h, -D.z)); // measure the angle of the head position relative to the downward vertical axis
	float const theta(phi - alpha); // total angle the bag needs to tilt away from the vertical Z-axis
	float const sin_theta(sin(theta)), cos_theta(cos(theta));
	if (fabs(cos_theta) < fabs(dir.z)) {dir.assign(((D.x / d_h) * sin_theta), ((D.y / d_h) * sin_theta), -cos_theta);} // only update if moved further out
	pushed_this_frame = 1;
	return (hard_coll ? 2 : 1);
}
bool punching_bag_t::knockback(room_object_t const &pb, point &pos, float radius, float eye_height, vector3d *cnorm) const {
	if (dir == -plus_z) return 0; // stationary, no energy; collision() handles this case
	// find the lowest zval in the shared Z-range and create a sphere of the punching bag radius at that point, and use this to push pos
	float const pb_len(pb.dz());
	vector3d const pb_delta(dir*pb_len);
	cylinder_3dw cylin(pb.get_cylinder());
	cylin.p1 = cylin.p2 + pb_delta; // bottom swings out
	float const zo1(max(cylin.p1.z, pos.z)), zo2(min(cylin.p2.z, pos.z+eye_height));
	if (zo2 < zo1) return 0; // no Z overlap
	float const t((cylin.p2.z - zo1)/pb_len); // bottom of shared Z-range; 0 at top, 1 at bottom
	point const sc(cylin.p2 + t*pb_delta); // center of punching bag colliding sphere
	vector3d const delta_xy(point(pos.x, pos.y, sc.z) - sc);
	float const rsum(radius + cylin.r1), dist(delta_xy.xy_mag());
	if (dist >= rsum) return 0;
	pos += ((rsum - dist)/dist)*delta_xy;
	return 1;
}
void punching_bag_t::apply_force(vector3d const &force) {
	vel += force; // not really a force but more of an impulse
	hit_this_frame = 1; // wake it up
}
bool punching_bag_t::update_physics() {
	if (dir == -plus_z && !hit_this_frame && !pushed_this_frame) return 0; // rest pos
	float const gravity = 9.81f; // acceleration of gravity (in game units/s^2)
	float const damping = 0.993f; // air resistance / joint friction (per frame decay)
	float const dt(fticks/TICKS_PER_SECOND);
	vector3d const old_vel(vel);

	if (pushed_this_frame) { // player kinematic
		//vel = (dir - last_dir) / dt; // calculate velocity based on how fast the player is actively shifting the bag
		vel = zero_vector; // held in place by the player
	}
	else { // dynamic spherical pendulum
		// gravity pulls strictly downward; the restoring torque is proportional to the horizontal component of the current dir
		float const dampen(pow(damping, dt * 60.0f)); // apply friction damping frame-rate independently
		vel.x += (-gravity * dir.x) * dt;
		vel.y += (-gravity * dir.y) * dt;
		vel.z  = 0.0f; // Z changes are handled by the spherical constraint
		vel.x *= dampen;
		vel.y *= dampen;
		dir    = (dir + vel * dt).get_norm(); // integrate position directly in 3D space
	}
	float const xy_mag(dir.xy_mag());

	if (!pushed_this_frame && !hit_this_frame && xy_mag > 0.25 && dot_product(vector3d(vel.x, vel.y, 0.0), vector3d(old_vel.x, old_vel.y, 0.0)) < 0.0) {
		gen_sound_thread_safe_at_player(SOUND_SQUEAK, 0.5*xy_mag*xy_mag, 0.8); // squeak when changing direction at the apex of the swing
	}
	last_dir = dir; // record dir before the next player push
	if (xy_mag < MIN_VELOCITY) {dir = -plus_z; vel = zero_vector;} // back to rest pos
	pushed_this_frame = hit_this_frame = 0; // reset
	return 1;
}

void building_t::update_player_interact_objects(point const &player_pos) { // Note: player_pos is in building space
	assert(interior);
	interior->update_elevators(*this, player_pos);
	update_creepy_sounds(player_pos);
	if (!has_room_geom()) return; // nothing else to do
	float const floor_spacing(get_window_vspace());
	float const player_radius(get_scaled_player_radius()), player_z1(player_pos.z - get_bldg_player_height()), player_z2(player_pos.z);
	bool const player_in_this_building(this == player_building);
	static point last_player_pos;
	bool const player_is_moving(player_pos != last_player_pos);
	point camera_rot(player_pos);
	int player_room_ix(-1);
	bool player_room_no_power(0);
	float hum_amt(0.0), hum_freq(0.0);
	building_alarm_active = 0; // reset for this frame
	
	if (player_in_this_building) {
		last_player_pos = player_pos;
		camera_rot      = get_inv_rot_pos(camera_rot); // rotate camera pos into building space; should we use camera_rot elsewhere below?
		player_room_ix  = get_room_containing_camera(camera_rot);
		if (player_in_elevator >= 3) {hum_amt += 0.2; hum_freq = 100.0;} // moving elevator sound
	}
	// update dynamic objects; run for current and connected buildings
	auto &objs(interior->room_geom->objs);

	for (auto c = objs.begin(); c != objs.end(); ++c) {
		if (camera_surf_collide && c->type == TYPE_OFF_CHAIR && c->rotates()) { // player push office chair
			if (c->z1() > player_z2 || c->z2() < player_z1) continue; // no zval overlap
			float const chair_radius(0.25*(c->dx() + c->dy())); // treat as a cylinder
			vector3d const delta((c->xc() - camera_rot.x), (c->yc() - camera_rot.y), 0.0); // in XY plane
			float const min_dist(1.2*(player_radius + chair_radius)); // use a larger radius, since collision detection should prevent intersections
			if (delta.xy_mag_sq() > min_dist*min_dist) continue; // no intersection
			float const dist(delta.xy_mag());
			cube_t new_obj(*c);
			new_obj.translate(delta*(1.01*(min_dist - dist)/dist)); // move slightly more so that we don't intersect on the next frame
			room_t const &room(get_room(c->room_id));
			if (!get_walkable_room_bounds(room).contains_cube_xy(new_obj)) continue; // not contained in interior part of the room
			if (is_obj_placement_blocked(new_obj, room, 1))                continue; // inc_open_doors=1
			auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators
			bool overlaps(0);

			for (auto i = objs.begin(); i != objs_end; ++i) {
				if (!i->no_coll() && i->intersects(new_obj) && i != c) {overlaps = 1; break;} // make sure to exclude ourself
			}
			if (overlaps) continue;
			c->copy_from(new_obj);
			c->flags |= RO_FLAG_MOVED; // not needed?
			// chairs block the AI, so must update backrooms path finding
			if (room.is_ext_basement()) {invalidate_nav_grid(room.get_floor_containing_zval(c->zc(), floor_spacing));}
			static float last_sound_tfticks(0);

			if ((tfticks - last_sound_tfticks) > 0.5*TICKS_PER_SECOND) { // play at most twice per second
				if (check_for_water_splash(cube_bot_center(new_obj), 0.9)) {} // check for splash
				else { // no splash, play squeak
					gen_sound_thread_safe_at_player(SOUND_SQUEAK, 0.2, 0.4); // lower pitch; should really use a rolling sound
					register_building_sound(player_pos, 0.2);
				}
				last_sound_tfticks = tfticks;
			}
			continue;
		}
		if (c->type == TYPE_THEFT_SENS) {
			bool const was_active(c->is_active());
			bool make_active(0);

			if (was_room_stolen_from(c->room_id)) {
				cube_t sensor_area(*c);
				sensor_area.d[c->dim][!c->dir] += (c->dir ? -1.0 : 1.0)*2.0*c->dz();
				sensor_area.z2() = sensor_area.z1() + floor_spacing;
				make_active = sensor_area.contains_pt(camera_rot);
			}
			if (make_active) { // raise the alarm
				point const center(c->get_cube_center());
				gen_sound_thread_safe(SOUND_ALARM, local_to_camera_space(center), 0.5, 0.85, 1.0, 1); // skip_if_already_playing=1
				register_building_sound(center, 1.0);
				c->flags |= RO_FLAG_IS_ACTIVE;
				building_alarm_active = 1;
			}
			else {c->flags &= ~RO_FLAG_IS_ACTIVE;} // clear the alarm
			if (make_active != was_active) {interior->room_geom->update_dynamic_draw_data();} // must update material used for flashing light
		}
		if (player_room_ix >= 0 && (int)c->room_id == player_room_ix) {
			if (c->type == TYPE_CEIL_FAN) {
				if (camera_rot.z < c->z2() && camera_rot.z > c->z1() - floor_spacing && ceiling_fan_is_on(*c, objs)) {
					float const dist(p2p_dist(camera_rot, c->get_cube_center())), sound_dist(2.0*floor_spacing);
					if (dist < sound_dist) {hum_amt += 0.15*(1.0 - dist/sound_dist); hum_freq = 90.0;}
				}
			}
			else if (c->type == TYPE_BRK_PANEL) {
				if (c->is_open()) {
					float const dist(p2p_dist(camera_rot, c->get_cube_center())), sound_dist(0.75*floor_spacing);
					if (dist < sound_dist) {hum_amt += 0.2*(1.0 - dist/sound_dist); hum_freq = 60.0;}
				}
			}
			else if (c->type == TYPE_LIGHT && !c->is_powered()) {player_room_no_power = 1;}
			//else if (c->type == TYPE_FURNACE) {} // or TYPE_HVAC_UNIT?
			//else if (c->type == TYPE_FRIDGE ) {}
		}
		// Note: no test of player_coll flag
		if (c->has_dstate()) {run_dynamic_obj_update(c, camera_rot, player_z1, player_is_moving);}
	} // for c
	if (player_in_this_building) { // interactions only run for player building
		if (player_in_closet) { // check for collisions with expanded objects in closets
			auto &expanded_objs(interior->room_geom->expanded_objs);

			for (auto c = expanded_objs.begin(); c != expanded_objs.end(); ++c) {
				if (c->type == TYPE_CLOTHES && sphere_cube_intersect(camera_rot, player_radius, *c)) { // shirt in a closet with the player
					assert(c != objs.begin());
					room_object_t &hanger(*(c-1)); // hanger is the previous object
					assert(hanger.type == TYPE_HANGER);
					bool const rot_dir(dot_product(c->get_dir(), (camera_rot - c->get_cube_center())) < 0);
					unsigned const add_flag(rot_dir ? RO_FLAG_ADJ_LO : RO_FLAG_ADJ_HI), rem_flag(rot_dir ? RO_FLAG_ADJ_HI : RO_FLAG_ADJ_LO);
					c->flags     |= ((c->type == TYPE_CLOTHES) ? RO_FLAG_ROTATING : 0) | add_flag;
					c->flags     &= ~rem_flag;
					hanger.flags |= RO_FLAG_ROTATING | add_flag; // play a sound as well?
					hanger.flags &= ~rem_flag;
				}
			} // for c
		}
		if (use_last_pickup_object || (tt_fire_button_down && !flashlight_on)) { // use object not active, and not using fire key without flashlight (space bar)
			maybe_use_last_pickup_room_object(camera_rot);
			use_last_pickup_object = 0; // reset for next frame
		}
		maybe_update_tape(camera_rot, 0); // end_of_tape=0
		point fire_pos;

		if (interior->room_geom->fire_manager.get_closest_fire(camera_rot, player_radius, player_z1, player_z2, &fire_pos)) {
			player_take_damage(0.006); // small amount of fire damage
			dist_to_fire_sq  = p2p_dist(camera_rot, fire_pos);
			dist_to_fire_sq *= dist_to_fire_sq;
		}
		if (point_in_extended_basement_not_basement(camera_rot) &&
			interior->room_geom->particle_manager.get_closest_particle(camera_rot, player_radius, player_z1, player_z2, PART_EFFECT_STEAM))
		{
			player_take_damage(0.002); // very small amount of steam damage; only for extended basements (not prison showers)
		}
		float const lava_damage_scale(get_lava_intensity());

		if (lava_damage_scale > 0.0) {
			point const feet_pos(camera_rot - get_player_eye_height()*plus_z);
			if (is_over_uncovered_floor(feet_pos)) {player_take_damage(0.01*lava_damage_scale);} // lava damage to player
			float const lava_zval(get_bcube_z1_inc_ext_basement() + get_floor_for_zval(camera_rot.z)*floor_spacing), z_kill_range(get_floor_thickness());
			cube_t kill_area(bcube);
			set_cube_zvals(kill_area, lava_zval-z_kill_range, lava_zval+z_kill_range);
			kill_animals_in_area(kill_area); // lava damage to rats and spiders
			dist_to_fire_sq  = fabs(feet_pos.z - lava_zval)/lava_damage_scale; // enables fire sound at max volume and heat wave postprocessing effect
			dist_to_fire_sq *= dist_to_fire_sq;
		}
		if (!player_room_no_power && player_room_ix >= 0 /*&& !is_house*/) { // check for sounds; should this be for office buildings only?
			room_t const &room(get_room(player_room_ix));
			unsigned const camera_floor(room.get_floor_containing_zval(camera_rot.z, floor_spacing));
			unsigned const room_type(room.get_room_type(camera_floor));
			assert(room_type < NUM_RTYPES);
			if      (room_type == RTYPE_UTILITY ) {hum_amt += 0.10; hum_freq =  60.0;}
			else if (room_type == RTYPE_SERVER && !is_datacenter()) {hum_amt += 0.20; hum_freq = 120.0;}
			else if (room_type == RTYPE_MACHINE ) {hum_amt += 0.10; hum_freq =  60.0;}
			else if (room_type == RTYPE_FACTORY ) {hum_amt += 0.05; hum_freq =  60.0;}
			else if (room_type == RTYPE_POWERGEN) {hum_amt += 0.07; hum_freq =  60.0;}
			//else if (room_type == RTYPE_SECURITY) {}
			//else if (room_type == RTYPE_SWIM    ) {}
			//else if (room_type == RTYPE_LAUNDRY ) {}
		}
	} // end player_in_this_building
	for (auto &pb : interior->room_geom->punching_bags) {
		if (pb.update_physics()) {interior->update_dynamic_draw_data();}
	}
	if (hum_amt > 0.0) {
		point hum_pos(player_pos);
		hum_pos.z += CAMERA_RADIUS; // above the player's head
		hum_pos   += CAMERA_RADIUS*cview_dir; // a bit in front
		play_hum_sound(hum_pos, hum_amt, 0.01*hum_freq);
	}
	if (is_factory() && interior->ind_info) {
		float dmin_sq(0.0);
		point nearest_cb;

		for (cube_t const &cb : interior->ind_info->conveyor_belts) {
			point const pos(cb.closest_pt(player_pos));
			float const dsq(p2p_dist_sq(player_pos, pos));
			if (nearest_cb == all_zeros || dsq < dmin_sq) {nearest_cb = pos; dmin_sq = dsq;}
		}
		if (nearest_cb != all_zeros && dmin_sq < 4.0*floor_spacing*floor_spacing) {
			gen_sound_thread_safe(SOUND_MACHINE, local_to_camera_space(nearest_cb), 1.0, 1.0, 1.0, 1); // skip_if_already_playing=1
		}
	}
	doors_next_frame(player_pos); // run for current and connected buildings
	interior->room_geom->next_frame(*this, player_pos);
	if (is_heavy_industrial()) {interior->ind_info->next_frame(interior->room_geom->particle_manager);} // update factory/powerplant smoke
	// update droplet spawners; only for player in basement/extended basement of this building
	if (player_in_this_building && player_in_basement) {update_droplet_spawners();}
}

void building_room_geom_t::next_frame(building_t &building, point const &player_pos) {
	particle_manager.next_frame(building);
	fire_manager.next_frame(particle_manager);
	// update steam emitters
	if (steam_emitters.empty() || player_in_basement < 3) return; // only update if player in extended basement
	int const room_id(building.get_room_containing_pt(player_pos));
	if (room_id < 0) return; // player not in a room of this building
	room_t const &room(building.get_room(room_id));
	static rand_gen_t rgen;
	static unsigned sound_iter(0);

	for (particle_source_t &s : steam_emitters) { // generate smoke
		s.time += fticks;
		if (s.time < s.next_time) continue;
		particle_manager.add_particle(s.pos, s.velocity, colorRGBA(WHITE, 0.75), s.radius, PART_EFFECT_STEAM, s.pid, 0.5); // coll_radius=0.5
		s.next_time = s.time + rgen.rand_uniform(0.08, 0.12)*TICKS_PER_SECOND;

		if (room.contains_pt(s.pos) && (sound_iter++ & 1) == 0) { // same room as player
			gen_sound_thread_safe(SOUND_HISS, building.local_to_camera_space(s.pos), 0.25, 1.0, 1.0, 0); // skip if playing?
		}
	} // for s
}

// particle_manager_t

void particle_manager_t::add_for_obj(room_object_t const &obj, float pradius, vector3d const &dir, float part_vel,
	unsigned min_parts, unsigned max_parts, unsigned effect, int parent_obj_id)
{
	assert(min_parts > 0 && min_parts <= max_parts);
	unsigned const num(min_parts + ((max_parts == min_parts) ? 0 : (rgen.rand()%(max_parts - min_parts + 1))));

	for (unsigned n = 0; n < num; ++n) {
		vector3d part_dir(rgen.signed_rand_vector_norm());
		if (dot_product(dir, dir) < 0.0) {part_dir.negate();}
		point pos;
		switch (obj.shape) {
		case SHAPE_CUBE  : pos = rgen.gen_rand_cube_point(obj); break;
		case SHAPE_SPHERE: pos = obj.get_cube_center() + sqrt(obj.get_radius()*obj.get_radius()*rgen.rand_float())*part_dir; break;
		case SHAPE_CYLIN : pos = obj.get_cube_center() + sqrt(obj.get_radius()*obj.get_radius()*rgen.rand_float())*part_dir; pos.z = rgen.rand_uniform(obj.z1(), obj.z2()); break;
		default: assert(0); // unsupported shape
		}
		vector3d const v(part_vel*rgen.rand_uniform(0.8, 1.25)*part_dir);
		particles.emplace_back(pos, v, WHITE, pradius*rgen.rand_uniform(0.8, 1.25), effect, parent_obj_id);
	}
}
void particle_manager_t::add_at_point(point const &center, float pradius, vector3d const &dir, float part_vel,
	unsigned min_parts, unsigned max_parts, unsigned effect, int parent_obj_id)
{
	room_object_t obj;
	obj.set_from_sphere(center, pradius);
	obj.shape = SHAPE_SPHERE;
	add_for_obj(obj, pradius, dir, part_vel, min_parts, max_parts, effect, parent_obj_id);
}

cube_t particle_manager_t::get_bcube() const {
	cube_t bcube;
	for (particle_t const &p : particles) {bcube.assign_or_union_with_sphere(p.pos, p.radius);}
	return bcube;
}

bool particle_manager_t::get_closest_particle(point const &pos, float xy_radius, float z1, float z2, unsigned type, point *part_pos) const {
	bool found(0);
	float dmin_sq(0.0);

	for (particle_t const &p : particles) {
		if (p.effect != type) continue;
		if (!dist_xy_less_than(pos, p.pos, (xy_radius + p.radius))) continue;
		if (p.pos.z < z1 || p.pos.z > z2) continue;
		float const dist_sq(p2p_dist_xy_sq(pos, p.pos));
		if (found && dist_sq >= dmin_sq)  continue; // not the closest
		dmin_sq = dist_sq;
		found   = 1;
		if (part_pos != nullptr) {*part_pos = p.pos;}
	} // for p
	return found;
}

void maybe_play_drip_sound(point const &pos, building_t const &building, float gain, float dist) {
	point const pos_cs(pos + get_camera_coord_space_xlate());
	if (!dist_less_than(pos_cs, get_camera_pos(), dist*building.get_window_vspace())) return; // too far away
	if (building.get_floor_for_zval(pos_cs.z) != building.get_floor_for_zval(get_camera_pos().z)) return; // different floor
	// Note: not checking view frustum because sound still plays when droplet is behind the player
	gen_sound_thread_safe(SOUND_WATER_DROP, pos_cs, gain);
}

bool skip_part_obj_coll(unsigned effect) {
	// steam passes through objects, so skip them; also used as an optimization;
	// skip objects as well for droplets as an optimization since they fall quickly straight down and it won't be obvious if they're wrong
	return (effect == PART_EFFECT_STEAM || effect == PART_EFFECT_DROPLET);
}
void particle_manager_t::next_frame(building_t &building) {
	if (particles.empty()) return;
	float const fticks_stable(min(fticks, 4.0f)); // clamp to 0.1s
	auto const &objs(building.interior->room_geom->objs);
	//                           in seconds:  none sparks clouds smoke splash bubble, droplet, steam, flash
	float const lifetimes[NUM_PART_EFFECTS] = {0.0, 2.5,   3.0,   2.0,  0.25,  2.0,    1.0,     2.0,   0.08};
	bool use_coll_cubes(particles.size() > 10); // if there are enough particles, extract collision cubes once
	vect_cube_t coll_cubes;

	if (use_coll_cubes) { // calculate bcube of coll_cubes
		cube_t parts_bcube;

		for (particle_t &p : particles) {
			if (!skip_part_obj_coll(p.effect)) {parts_bcube.assign_or_union_with_sphere(p.pos, p.get_sphere_coll_radius());}
		}
		if (parts_bcube.is_all_zeros()) {use_coll_cubes = 0;} // no parts have collisions
		else {building.interior->get_collidable_obj_cubes(coll_cubes, &parts_bcube);}
	}
	for (particle_t &p : particles) {
		point const p_last(p.pos);
		p.pos  += fticks_stable*p.vel;
		p.time += fticks_stable;
		float const lifetime(p.time/(lifetimes[p.effect]*TICKS_PER_SECOND));
		if (lifetime > 1.0) {p.effect = PART_EFFECT_NONE; continue;} // end of life
		
		if (p.effect == PART_EFFECT_SPARK) {
			p.color = get_glow_color(2.0*lifetime, 1); // fade=1
			apply_building_gravity(p.vel.z, 0.5*fticks_stable); // half gravity
		}
		else if (p.effect == PART_EFFECT_FLASH) {
			p.color.A = 1.0 - lifetime; // transition to transparent
		}
		else if (p.effect == PART_EFFECT_CLOUD) { // form fire extinguisher
			p.radius = p.init_radius*(1.0 + 4.0*lifetime); // radius increases over lifetime
			apply_building_gravity(p.vel.z, 0.05*fticks_stable); // very small gravity
		}
		else if (p.effect == PART_EFFECT_SMOKE) { // floats up
			p.radius = p.init_radius*(1.0 + 3.0*lifetime); // radius increases over lifetime
			p.color  = colorRGBA(DK_GRAY*(1.0 - lifetime), p.alpha*(1.0 - lifetime)); // dark gray => transparent black
			//if (building.is_heavy_industrial() && p.pos.z > building.ground_floor_z1) {} // should factory/powerplant smoke be different?
		}
		else if (p.effect == PART_EFFECT_STEAM) { // color remains constant
			p.radius = p.init_radius*(1.0 + ((p.vel.z < 0.0) ? 15.0 : 3.0)*lifetime); // radius increases over lifetime, faster for steam leaks pointed down (not showers)
		}
		else if (p.effect == PART_EFFECT_SPLASH) {
			p.radius  = p.init_radius*(1.0 + 1.0*lifetime); // radius increases over lifetime
			p.color.A = 1.0 - lifetime; // transition to transparent
			continue; // no collision detection
		}
		else if (p.effect == PART_EFFECT_BUBBLE) { // floats up
			for (cube_t const &c : building.interior->ceilings) { // check if we hit a building ceiling
				if (sphere_cube_intersect(p.pos, p.radius, c)) {p.pos.z = c.z1() - p.radius;} // keep under the bottom of the ceiling
			}
			if (p.pos.z > building.interior->water_zval) {p.effect = PART_EFFECT_NONE;} // remove when it hits the water line
			continue; // done - no other collisions
		}
		else if (p.effect == PART_EFFECT_DROPLET) {
			if (building.has_water() && p.pos.z < building.interior->water_zval) { // splash and die
				p.effect = PART_EFFECT_SPLASH; // turn into a spash
				p.radius = 8.0*p.radius;
				p.pos.z  = building.interior->water_zval + 1.6*p.radius; // above the water surface (final radius is 2x original)
				p.vel    = zero_vector;
				p.color  = WHITE;
				add_water_splash(p.pos, 1.5*p.radius, 0.25, 1); // is_droplet=1
				maybe_play_drip_sound(p.pos, building, 0.1, 2.0);
				continue;
			}
			apply_building_gravity(p.vel.z, 0.67*fticks_stable); // 2/3 gravity
		}
		else {assert(0);}
		// check for collisions and apply bounce, similar to balls
		float const bounce_scale = 0.5;
		vector3d cnorm;
		int obj_ix(-1);
		float hardness(0.0);
		auto self(objs.end());
		cube_t skip_obj;

		if (p.parent_obj_id >= 0) {
			assert((unsigned)p.parent_obj_id < objs.size());
			self = objs.begin() + p.parent_obj_id;
			skip_obj = *self;
		}
		bool skip_objects(skip_part_obj_coll(p.effect)), had_coll(0);
		float const c_radius(p.get_sphere_coll_radius());

		if (use_coll_cubes && !skip_objects) { // optimization for many particles case
			for (cube_t const &c : coll_cubes) {
				if (c != skip_obj) {had_coll |= sphere_cube_int_update_pos(p.pos, c_radius, c, p_last, 0, &cnorm);}
			}
			skip_objects = 1;
		}
		had_coll |= building.interior->check_sphere_coll(building, p.pos, p_last, c_radius, self, cnorm, hardness, obj_ix, 0, skip_objects); // is_ball=0

		if (had_coll) {
			if (p.effect == PART_EFFECT_CLOUD || p.effect == PART_EFFECT_SMOKE || p.effect == PART_EFFECT_DROPLET || p.effect == PART_EFFECT_STEAM) { // no bounce
				if (p.effect == PART_EFFECT_DROPLET) {maybe_play_drip_sound(p.pos, building, 0.05, 1.0);} // droplet hitting something other than water
				p.effect = PART_EFFECT_NONE;
				continue;
			}
			apply_floor_vel_thresh(p.vel, cnorm);
			bool const bounced(apply_object_bounce(p.vel, cnorm, bounce_scale*hardness, 0)); // on_floor=0
			
			// sparks create fires on floor coll on the first bounce when still hot, 10% of the time
			if (p.effect == PART_EFFECT_SPARK && bounced && p.bounce_count == 0 && lifetime < 0.5 && cnorm == plus_z && rgen.rand_float() < 0.1) {
				building.register_spark_floor_hit(p.pos);
			}
			if (bounced) {++p.bounce_count;}
		}
		point const prev_pos(p.pos);

		if (building.move_sphere_to_valid_part(p.pos, p_last, p.radius) && p.pos != prev_pos) { // collision with exterior wall
			apply_object_bounce(p.vel, (p.pos - prev_pos).get_norm(), bounce_scale, 0); // on_floor=0
		}
	} // for p
	// remove dead particles
	particles.erase(std::remove_if(particles.begin(), particles.end(), [](particle_t const &p) {return (p.effect == PART_EFFECT_NONE);}), particles.end());
}

// fire_manager_t

void fire_manager_t::spawn_fire(point const &pos, float size) {
	size *= rgen.rand_uniform(0.8, 1.25); // randomize size a bit

	for (fire_t &f : fires) { // merge if near other fires
		if (!dist_less_than(pos, f.pos, (size + f.radius))) continue;
		f.max_radius = sqrt(f.max_radius*f.max_radius + size*size); // increase radius
		return;
	}
	fires.emplace_back(pos, size);
}
cube_t fire_manager_t::get_bcube() const {
	cube_t bcube;
	for (fire_t const &f : fires) {bcube.assign_or_union_with_cube(f.get_bcube());}
	return bcube;
}
bool fire_manager_t::get_closest_fire(point const &pos, float xy_radius, float z1, float z2, point *fire_pos) const {
	bool found(0);
	float dmin_sq(0.0);

	for (fire_t const &f : fires) {
		if (!dist_xy_less_than(pos, f.pos, (xy_radius + f.radius))) continue;
		if (f.pos.z > z2 || (f.pos.z + f.get_height()) < z1)        continue;
		float const dist_sq(p2p_dist_xy_sq(pos, f.pos));
		if (found && dist_sq >= dmin_sq) continue; // not the closest
		dmin_sq = dist_sq;
		found   = 1;
		if (fire_pos != nullptr) {*fire_pos = f.pos;}
	} // for f
	return found;
}
void fire_manager_t::add_fire_bcubes_for_cube(cube_t const &sel_cube, vect_cube_t &fire_bcubes) const {
	for (fire_t const &f : fires) {
		cube_t const bcube(f.get_bcube());
		if (bcube.intersects(sel_cube)) {fire_bcubes.push_back(bcube);}
	}
}
void fire_manager_t::put_out_fires(point const &p1, point const &p2, float radius) { // area can be cylindrical
	for (fire_t &f : fires) {
		bool hit(dist_less_than(p1, f.pos, radius)); // sphere
		if (p1 != p2) {hit |= (dist_less_than(p2, f.pos, radius) || pt_line_seg_dist_less_than(f.pos, p1, p2, radius));} // extend to capsule shape
		if (hit) {f.max_radius = 0.0;}
	}
}
void fire_manager_t::next_frame(particle_manager_t &particle_manager) {
	float const fticks_stable(min(fticks, 4.0f)); // clamp to 0.1s

	for (fire_t &f : fires) {
		f.time += fticks_stable;
		float const lifetime(f.time/(4.0*TICKS_PER_SECOND)); // 4s
		if (lifetime < 0.3) {f.radius = (lifetime/0.3)*f.max_radius;} // grow at start of life
		if (lifetime > 0.7) {f.radius = (1.0 - (lifetime - 0.7)/0.3)*f.max_radius;} // shink at end of life
		// slow random drift? would need to check object collisions
		if (f.time < f.next_smoke_time) continue;
		particle_manager.add_particle((f.pos + 1.1*f.radius*plus_z), SMOKE_VELOCITY*plus_z, DK_GRAY, f.radius, PART_EFFECT_SMOKE); // generate smoke
		f.next_smoke_time = f.time + rgen.rand_uniform(0.25, 0.5)*TICKS_PER_SECOND;
	} // for f
	// remove dead fires
	fires.erase(std::remove_if(fires.begin(), fires.end(), [](fire_t const &f) {return (f.max_radius == 0.0 || f.radius < 0.0);}), fires.end());
}

void building_t::register_spark_floor_hit(point const &pos) {
	if (!has_room_geom()) return;
	float const wall_thickness(get_wall_thickness()), z_range(0.1*wall_thickness), z1(pos.z - z_range), z2(pos.z + z_range), fire_size(1.2*wall_thickness);
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (i->type != TYPE_RUG) continue; // currently, only rugs can be burned
		if (!i->contains_pt_xy(pos) || i->z1() > z2 || i->z2() < z1) continue; // no collision
		point const fpos(pos.x, pos.y, (i->z2() + 0.01*wall_thickness));
		interior->room_geom->fire_manager .spawn_fire   (fpos,     fire_size);
		interior->room_geom->decal_manager.add_burn_spot(fpos, 2.4*fire_size); // add black spot on the rug
		record_building_damage(10.0);
		break; // spawn only one fire
	} // for i
}

// elevators

bool building_interior_t::update_elevators(building_t const &building, point const &player_pos) { // Note: player_pos is in building space
	if (elevators_disabled) return 0;
	float const z_space(0.05*building.get_floor_thickness()); // to prevent z-fighting
	float const delta_open_amt(min(1.0f, 2.0f*fticks/TICKS_PER_SECOND)); // 0.5s for full open
	float const elevator_wait_time(5.0*TICKS_PER_SECOND); // 5s
	static int prev_move_dir(2); // starts at not-moving
	vect_room_object_t &objs(room_geom->objs);
	bool was_updated(0), update_ddd(0), update_ref(0);

	// Note: the player can only be in one elevator at a time, but they can push the call button for one elevator and get into another, so we have to check all elevators
	for (auto e = elevators.begin(); e != elevators.end(); ++e) { // find containing elevator (optimization + need to know z-range of elevator shaft)
		e->is_moving = 0; // reset this frame

		if (e->at_dest || !e->was_called()) { // stopped on a floor (either in between stops or at the end of the call requests)
			if (e->no_buttons && e->contains_pt(player_pos)) { // player stuck in elevator with no buttons - open doors
				e->open_amt = min((e->open_amt + delta_open_amt), 1.0f);
				update_ddd  = update_ref = 1; // regen verts for door
				continue;
			}
			bool const time_for_doors_to_close(e->at_dest_frame > 0 && frame_counter > (e->at_dest_frame + elevator_wait_time) && !e->hold_doors);

			if (!e->was_called() && e->open_amt > 0.0 && time_for_doors_to_close) { // inactive, close the doors
				e->open_amt = max((e->open_amt - delta_open_amt), 0.0f);
				if (e->open_amt == 0.0) {e->at_dest_frame = 0;} // done waiting/closing
				e->at_dest  = 0; // reset for next cycle
				update_ddd  = update_ref = 1; // regen verts for door
			}
			else if (e->open_amt == 1.0) { // doors are fully open
				if (e->at_dest_frame == 0) { // not yet waiting
					e->at_dest_frame = frame_counter; // record the time when the doors are first fully open
				}
				else if (e->was_called() && time_for_doors_to_close) { // called to another floor, and we've waited long enough
					e->at_dest_frame = 0; // done waiting
					e->at_dest = 0; // should no longer get into this case on the next frame and should instead get into the movement logic below
				}
			}
			else if (e->open_amt > 0.0) { // doors are partially open - continue to open fully
				e->open_amt = min((e->open_amt + delta_open_amt), 1.0f);
				update_ddd  = update_ref = 1; // regen verts for door
			}
			continue;
		}
		if (e->hold_doors) {
			if (e->open_amt < 1.0) { // open doors
				e->open_amt = min((e->open_amt + delta_open_amt), 1.0f);
				update_ddd  = update_ref = 1; // regen verts for door
			}
			continue;
		}
		e->at_dest_frame = 0; // reset just in case, since we're not in a waiting state
		assert(e->car_obj_id < objs.size());
		room_object_t &obj(objs[e->car_obj_id]); // elevator car for this elevator
		assert(obj.type == TYPE_ELEVATOR && obj.room_id == (e - elevators.begin())); // sanity check
		float const target_zval(e->get_target_zval()), ez1(obj.z1());

		if (e->open_amt > 0.0 && target_zval != ez1) { // doors not yet closed, and not at target zval
			e->open_amt = max((e->open_amt - delta_open_amt), 0.0f); // close the doors
			update_ddd  = update_ref = 1; // regen verts for door
			continue;
		}
		if (e->hold_movement) continue; // hold for this frame only
		bool const move_dir(target_zval > ez1); // 0=down, 1=up
		if (target_zval != ez1) {e->going_up = move_dir;} // only update if the elevator is moving/not stopped at the dest
		assert(e->button_id_start < e->button_id_end && e->button_id_end <= objs.size());
		float dist(min(0.5f*CAMERA_RADIUS, 0.04f*obj.dz()*fticks)*(move_dir ? 1.0 : -1.0)); // clamp to half camera radius to avoid falling through the floor for low framerates
		// check if any called floors are closer than the current one and in the correct direction; if so, move them to the front of the queue
		e->move_closest_in_dir_to_front(ez1, move_dir);
		if (e->was_called() && fabs(target_zval - ez1) < fabs(dist)) {dist = (target_zval - ez1);} // move to position
		else if (move_dir) {min_eq(dist, (e->z2() - obj.z2() - z_space));} // going up
		else               {max_eq(dist, (e->z1() - obj.z1() + z_space));} // going down
		update_ddd = 1;

		if (fabs(dist) < 0.001*z_space) { // no movement; maybe at target_zval or top/bottom of elevator shaft (check with a tolerance)
			max_eq(e->open_amt, delta_open_amt); // begin to open if not already open
			e->register_at_dest(); // will remove the current call request
			obj.flags |= RO_FLAG_OPEN;

			// disable all call buttons for this elevator that are no longer called
			for (auto j = objs.begin() + e->button_id_start; j != objs.begin() + e->button_id_end; ++j) {
				if (j->type == TYPE_BLOCKER || j->type == TYPE_ELEC_WIRE) continue; // button was removed?
				assert(j->type == TYPE_BUTTON);
				unsigned const up_down_mask((j->flags & RO_FLAG_ADJ_TOP) ? 2 : ((j->flags & RO_FLAG_ADJ_BOT) ? 1 : 3)); // top=up, bot=down, neither=both
				if (!j->is_active() || e->was_floor_called(j->obj_id, up_down_mask)) continue; // already unlit, or this floor has also been called
				j->flags &= ~RO_FLAG_IS_ACTIVE; // clear active/lit state
				room_geom->invalidate_small_geom(); // need to regen object data due to lit state change
			}
			point const sound_pos(obj.get_cube_center());
			gen_sound_thread_safe(SOUND_BEEP, building.local_to_camera_space(sound_pos), 0.5, 0.75); // lower frequency beep
			register_building_sound(sound_pos, 0.5);
			continue;
		}
		obj.translate_dim(2, dist); // translate in Z
		obj.item_flags = uint16_t(floor((obj.zc() - e->z1())/building.get_elevator_floor_spacing(*e))); // set current floor
		e->is_moving   = 1;
		assert(e->light_obj_id < objs.size());
		room_object_t &light(objs[e->light_obj_id]); // light for this elevator

		if (light.type != TYPE_BLOCKER) { // translate light as well, if not taken
			assert(light.type == TYPE_LIGHT);
			light.translate_dim(2, dist); // translate in Z
			room_geom->invalidate_lights_geom(); // or make elevator lights part of the elevator instead?
			building.register_indir_lighting_state_change(e->light_obj_id);
		}
		for (auto j = objs.begin() + e->button_id_start; j != objs.begin() + e->button_id_end; ++j) {
			if (j->type == TYPE_BLOCKER || j->type == TYPE_ELEC_WIRE) continue; // button was removed?
			assert(j->type == TYPE_BUTTON);
			if (j->in_elevator()) {j->translate_dim(2, dist);} // interior panel button, translate in Z
		}
		if ((int)move_dir != prev_move_dir && obj.contains_pt(player_pos)) { // moving, and player is in the elevator
			gen_sound_thread_safe_at_player(SOUND_SLIDING, 0.75, 1.0, 1); // play this sound when the elevator starts moving or changes direction; skip_if_already_playing=1
			register_building_sound(player_pos, 0.4);
		}
		prev_move_dir = move_dir;
		was_updated   = 1;
	} // for e
	for (auto &e : elevators) {e.hold_doors = e.hold_movement = 0;} // reset frame state
	if (update_ddd) {update_dynamic_draw_data();} // clear dynamic material vertex data (for all elevators) and recreate their VBOs
	if (update_ref) {register_reflection_update();}
	if (was_updated) return 1;
	prev_move_dir = 2;
	return 0;
}

bool elevator_t::was_floor_called(unsigned floor_ix, unsigned up_down_mask) const {
	for (call_request_t const &cr : call_requests) {
		if (cr.floor_ix == floor_ix && (cr.req_dirs & up_down_mask) != 0) return 1;
	}
	return 0;
}
void elevator_t::call_elevator(unsigned floor_ix, float targ_z, unsigned req_dirs, bool inside_press) {
	// Note: the only case I'm not sure about is if someone on floor 2 pushes the down call button and someone on floor 3 pushes the down call button
	// before the other person gets into the elevator; I think the elevator should go to floor 2 and then down;
	// but what if the person getting in on floor 2 actually presses the button for floor 3? does it go up in that case even though they pressed the down call button?
	for (call_request_t &cr : call_requests) {
		if (cr.floor_ix != floor_ix) continue; // duplicate press for this floor
		bool const prev_ip(cr.inside_press);
		cr.req_dirs     |= req_dirs; // combine up/down flags
		cr.inside_press |= inside_press;
		if (inside_press && !prev_ip) {stable_sort(call_requests.begin(), call_requests.end());} // prioritize inside press if changed
		return;
	} // for cr
	call_requests.emplace_back(floor_ix, targ_z, req_dirs, inside_press); // place the request at the end to make this the last floor visited
	if (inside_press) {stable_sort(call_requests.begin(), call_requests.end());} // prioritize inside press
}
void elevator_t::register_at_dest() {
	if (at_dest) return; // duplicate call; can this happen?
	//assert(!call_requests.empty()); // too strong?

	if (!call_requests.empty()) {
		uint8_t &req_dirs(call_requests.front().req_dirs);

		if (stop_on_passing_floor && call_requests.size() > 1) { // only valid if there's another call request
			// if both up and down buttons were pressed (req_dirs == 3), we should unset one dir but leave the other;
			// if this is a stop along the way (stop_on_passing_floor==1), we should unset the one in the current elevator dir;
			// TODO: but if this is the end stop of the elevator, we don't know which dir because we're not tracking which of the up/down button was pressed first;
			// furthermore, even setting req_dirs in this case can cause the elevator to deadlock if the occupant presses a button that causes it to move in the wrong direction
			// Note: we can't rely on going_up because we may be at a stop where the elevator reverses direction, and going_up hasn't yet been updated
			bool const real_going_up(call_requests[0].floor_ix < call_requests[1].floor_ix); // call_requests[0].floor_ix should be our current floor
			req_dirs &= (real_going_up ? 1 : 2);
			// if we still have a call, move this CR to the back so that it's picked up after we reverse direction; will be popped below
			if (req_dirs != 0) {call_requests.push_back(call_requests.front());}
		}
		call_requests.pop_front();
	}
	at_dest = 1;
	stop_on_passing_floor = 0; // reset for next cycle
}
void elevator_t::move_closest_in_dir_to_front(float zval, bool dir) {
	assert(was_called());
	auto new_front(call_requests.end());
	float dzmin(dz()); // start at a large value

	for (auto cr = call_requests.begin(); cr != call_requests.end(); ++cr) {
		if ((cr->zval > zval) != dir) continue; // floor in the wrong direction compared to elevator movement
		if (cr != call_requests.begin() && !(cr->req_dirs & (1<<unsigned(dir)))) continue; // call in the wrong direction compared to elevator movement (okay if the front)
		float const dz(fabs(cr->zval - zval));
		if (dz < dzmin) {new_front = cr; dzmin = dz;}
	}
	assert(new_front != call_requests.end()); // a dest floor must have been found

	if (new_front != call_requests.begin()) { // closest is not the front; swap with the front
		call_request_t const v(*new_front); // deep copy
		call_requests.erase(new_front);
		call_requests.push_front(v);
		stop_on_passing_floor = 1; // flag so that we can set the up/down call button state correctly
	}
}
cube_t elevator_t::get_bcube_padded(float front_pad, float all_sides_pad) const {
	cube_t tc(*this);
	tc.d[dim][dir] += front_pad*(dir ? 1.0 : -1.0); // add extra space in front of the elevator
	if (all_sides_pad > 0.0) {tc.expand_by_xy(all_sides_pad);}
	return tc;
}

void building_t::register_button_event(room_object_t const &button) {
	// here room_id is elevator_id (buttons are only used with elevators)
	bool const is_up(button.flags & RO_FLAG_ADJ_TOP);
	call_elevator_to_floor(get_elevator(button.room_id), button.obj_id, button.in_elevator(), is_up); // floor_ix=button.obj_id
}
void building_t::call_elevator_to_floor(elevator_t &elevator, unsigned floor_ix, bool is_inside_elevator, bool is_up) {
	if (interior->elevators_disabled) return; // nope
	float const targ_z(elevator.z1() + max(get_elevator_floor_spacing(elevator)*floor_ix, 0.05f*get_floor_thickness())); // bottom of elevator car for this floor
	assert(targ_z <= bcube.z2()); // sanity check
	// inside: check if button is above or below current elevator car pos, otherwise depends on the call button pressed
	bool const dest_is_up(targ_z > interior->room_geom->objs[elevator.car_obj_id].z1());
	unsigned const req_dirs(is_inside_elevator ? (dest_is_up ? 2 : 1) : (is_up ? 2 : 1));
	elevator.call_elevator(floor_ix, targ_z, req_dirs, is_inside_elevator);
}

void clamp_sphere_xy(point &pos, cube_t const &c, float radius) {
	cube_t bounds(c);
	bounds.expand_by_xy(-radius); // must fit entire sphere
	bounds.clamp_pt_xy(pos);
}
// applies to balls; Note: only moves in XY
bool building_t::move_sphere_to_valid_part(point &pos, point const &p_last, float radius) const {
	point const init_pos(pos);

	if (has_attic() && pos.z > get_attic_floor_z1()) { // special case handling for attic
		for (auto i = parts.begin(); i != get_real_parts_end(); ++i) {
			if (!i->contains_pt_xy(p_last)) continue; // not the part containing the previous pos (assumes parts are not stacked)
			clamp_sphere_xy(pos, *i, (4.0*radius + get_attic_beam_depth())); // include extra space for attics (approximate)
			if (pos != init_pos) return 1;

			if (pos.z > p_last.z) { // rising; check if above attic roof
				float const move_zmin(max(p_last.z, get_attic_floor_z1()+radius));

				while (pos.z > move_zmin && !point_under_attic_roof(point(pos.x, pos.y, pos.z+radius))) {
					pos.z = min(pos.z-0.1f*radius, move_zmin); // shift down by 10% of radius until we hit the prev zval or attic floor, or we no longer collide with the roof
				}
			}
			return (pos != init_pos);
		} // for i
	}
	else {
		float xy_area_contained(0.0);
		cube_t sphere_bcube; sphere_bcube.set_from_sphere(pos, radius);
		cube_t const clamp_cube((has_basement() && pos.z < ground_floor_z1) ? get_full_basement_bcube() : bcube);
		clamp_sphere_xy(pos, clamp_cube, radius); // keep pos within the valid building bcube

		for (auto i = parts.begin(); i != get_real_parts_end_inc_sec(); ++i) {
			if (pos.z >= i->z1() && pos.z < i->z2()) {accumulate_shared_xy_area(*i, sphere_bcube, xy_area_contained);}
		}
		if (has_ext_basement() && (pos.z - radius) < ground_floor_z1) { // use the ext basement hallway if pos is in the basement, otherwise use the entire ext basement
			cube_t const &basement_cube(point_in_extended_basement_not_basement(pos) ? interior->basement_ext_bcube : get_ext_basement_entrance());
			accumulate_shared_xy_area(basement_cube, sphere_bcube, xy_area_contained);
		}
		if (xy_area_contained > 0.99*sphere_bcube.dx()*sphere_bcube.dy()) { // sphere contained in union of parts (not outside the building)
			if (pos != init_pos) return 1;

			if (!check_cube_within_part_sides(sphere_bcube)) { // outside the building
				int const part_ix(get_part_ix_containing_pt(pos));
				if (part_ix >= 0 && do_sphere_coll_polygon_sides(pos, parts[part_ix], radius, 1, get_part_ext_verts(part_ix), nullptr)) return 1; // interior_coll=1
			}
			return 0;
		}
		// find part containing p_last and clamp to that part
		for (auto i = parts.begin(); i != get_real_parts_end_inc_sec(); ++i) {
			if (!i->contains_pt(p_last)) continue; // not the part containing the previous pos
			clamp_sphere_xy(pos, *i, radius);
			return 1;
		}
		if (point_in_extended_basement(p_last)) { // Note: no need to check for individual ext basement rooms, as interior wall collisions should handle this
			clamp_sphere_xy(pos, interior->basement_ext_bcube, radius);
			return 1;
		}
	}
	//assert(0); // should never get here (except for FP error?)
	pos = p_last; // restore original position
	return 1;
}

// ray queries

// center, -x, +x, -y, +y, -z, +z; assumes pts is at least size 7/5 for skip_z=0/1
void get_sphere_boundary_pts(point const &center, float radius, point *pts, bool skip_z=0) {
	pts[0] = center;

	for (unsigned dim = 0, ix = 1; dim < (skip_z ? 2U : 3U); ++dim) {
		vector3d dir;
		dir[dim]  = radius;
		pts[ix++] = center - dir;
		pts[ix++] = center + dir;
	}
}

// returns true if ray ends inside cubes; similar to code in building_t::refine_light_bcube(), but also clips in Z
bool trace_ray_through_cubes(vect_cube_t const &cubes, point const &p1, point const &p2, float tolerance) {
	point cur_pt(p1);
	auto prev_part(cubes.end());

	for (unsigned n = 0; n < cubes.size(); ++n) { // could be while(1), but this is safer in case we run into an infinite loop due to FP errors
		bool found(0);

		for (auto p = cubes.begin(); p != cubes.end(); ++p) {
			cube_t tc(*p);
			tc.expand_by(tolerance);
			if (p == prev_part || !tc.contains_pt(cur_pt)) continue; // ray does not continue into this new part
			point tmp_pt(cur_pt), new_pt(p2);
			if (do_line_clip(tmp_pt, new_pt, p->d)) {cur_pt = new_pt; prev_part = p; found = 1; break;} // ray continues into this part
		}
		if (!found)       return 0; // ray has exited the cubes, done
		if (cur_pt == p2) return 1; // we've reached the end point, done
	} // for n
	return 0; // ray has exited the cubes
}
bool building_t::check_line_intersect_doors(point const &p1, point const &p2, bool inc_open) const {
	// is it more efficient to iterate over interior->door_stacks? only if inc_open=0 (the common case)?
	float const zmin(min(p1.z, p2.z)), zmax(max(p1.z, p2.z));

	for (auto i = interior->doors.begin(); i != interior->doors.end(); ++i) {
		if (!inc_open && i->open)             continue; // check only closed doors
		if (i->z1() > zmax || i->z2() < zmin) continue; // check Z-range

		if (i->open) {
			cube_t door_bounds(*i);
			door_bounds.expand_by_xy(i->get_width());
			if (!door_bounds.line_intersects(p1, p2)) continue; // check intersection with rough/conservative door bounds (optimization)
			tquad_with_ix_t const door(set_interior_door_from_cube(*i));
			//float const thickness(i->get_thickness()); // for now, we ignore the door thickness since it shouldn't really make a difference
			float t(0.0); // unused
			if (line_poly_intersect(p1, p2, door.pts, door.npts, door.get_norm(), t)) return 1;
		}
		else if (i->get_true_bcube().line_intersects(p1, p2)) return 1; // test line bcube?
	} // for i
	return 0;
}
bool building_t::is_pt_visible(point const &p1, point const &p2) const {
	if (!interior) return 1;
	if (is_light_occluded(p1, p2)) return 0; // okay to call for non-light point; checks walls, ceilings, and floors
	
	if (parts.size() == 1) {} // single part, no check necessary
	else if (p1.z < ground_floor_z1) { // in the basement
		if (has_ext_basement()) {
			vect_cube_t cubes; // static?
			cubes.push_back(get_basement());
			cubes.push_back(interior->basement_ext_bcube);
			if (!trace_ray_through_cubes(cubes, p1, p2, 0.01*get_wall_thickness())) return 0;
		} // else only basement, not need to trace exterior walls
	}
	else {
		if (!trace_ray_through_cubes(parts, p1, p2, 0.01*get_wall_thickness())) return 0; // view blocked by exterior wall (ignores windows)
	}
	if (check_line_intersect_doors(p1, p2)) return 0;
	return 1;
}
bool building_t::is_sphere_visible(point const &center, float radius, point const &pt) const {
	if (!interior) return 1;
	point pts[7];
	get_sphere_boundary_pts(center, radius, pts);
	for (unsigned n = 0; n < 7; ++n) {if (is_pt_visible(pts[n], pt)) return 1;}
	return 0;
}

bool building_t::is_pt_lit(point const &pt) const {
	if (!has_room_geom()) return 0; // no lights
	int const room_id(get_room_containing_pt(pt)); // call this only once on center in is_sphere_lit()?
	if (room_id < 0) return 0; // outside building?
	room_t const &room(get_room(room_id));
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (!i->is_light_type() || !i->is_light_on() || i->in_closet()) continue; // not a light, or light not on; skip closet lights
		bool const same_room((int)i->room_id == room_id);
		//if (!same_room) continue; // different room (optimization); too strong?
		//bool const same_floor(fabs(i->z1() - pt.z) < floor_spacing); // doesn't work with lamps
		bool const same_floor(room.is_single_floor || get_floor_for_zval(pt.z) == get_floor_for_zval(i->z1()));
		if (!i->has_stairs() && !same_floor) continue; // different floors, and no stairs (optimization)
		if (same_floor && same_room) return 1; // same floor of same room, should be visible (optimization)
		point const center(i->get_cube_center());
		if (!dist_less_than(center, pt, 0.95*get_radius_for_room_light(*i))) continue;
		if (is_pt_visible(center, pt)) return 1; // likely returns true if same room
	} // for i
	return 0;
}
bool building_t::is_sphere_lit(point const &center, float radius) const {
	if (!has_room_geom()) return 0; // no lights (optimization)
	point pts[7];
	get_sphere_boundary_pts(center, radius, pts);
	for (unsigned n = 0; n < 7; ++n) {if (is_pt_lit(pts[n])) return 1;}
	return 0;
}
bool building_t::is_room_lit(int room_id, float zval) const {
	if (room_id < 0) return 0; // outside building?
	room_t const &room(get_room(room_id));
	auto objs_end(interior->room_geom->get_placed_objs_end()); // skip buttons/stairs/elevators

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (!i->is_light_type() || !i->is_light_on() || i->light_is_out() || i->in_closet()) continue; // not a light, light not on, or broken; skip closet lights
		if ((int)i->room_id != room_id) continue; // different room
		if (room.is_single_floor || get_floor_for_zval(zval) == get_floor_for_zval(i->z1())) return 1; // same floor - lit
	}
	return 0;
}

// room objects

// used for pushing objects and opening books
bool building_t::is_obj_pos_valid(room_object_t const &obj, bool keep_in_room, bool allow_block_door, bool check_stairs) const {
	assert(interior);
	room_t const &room(get_room(obj.room_id));

	if (keep_in_room) { // check room bounds; should this apply to the attic as well?
		cube_t place_area(room);
		place_area.expand_by_xy(-0.99*get_trim_thickness()); // shrink to exclude wall trim
		if (!place_area.contains_cube(obj)) return 0; // outside the room
	}
	bool contained_in_part(0);

	for (auto p = parts.begin(); p != get_real_parts_end_inc_sec(); ++p) {
		if (p->contains_cube(obj)) {contained_in_part = 1; break;}
	}
	if (!contained_in_part && !cube_in_attic(obj) && !interior->basement_ext_bcube.contains_cube(obj)) return 0;

	for (unsigned d = 0; d < 2; ++d) { // check for wall intersection
		if (has_bcube_int_no_adj(obj, interior->walls[d])) return 0;
	}
	for (auto const &ds : interior->door_stacks) {
		if (ds.z1() > obj.z2() || ds.z2() < obj.z1()) continue; // wrong floor for this stack/part
		// calculate door bounds for bcube test, assuming it's open
		cube_t door_bounds(ds);
		door_bounds.expand_by_xy(ds.get_width());
		if (!door_bounds.intersects(obj)) continue; // optimization
		assert(ds.first_door_ix < interior->doors.size());

		for (unsigned dix = ds.first_door_ix; dix < interior->doors.size(); ++dix) {
			door_t const &door(interior->doors[dix]);
			if (!ds.is_same_stack(door)) break; // moved to a different stack, done

			if (!door.open) { // closed
				if (!keep_in_room && door.get_true_bcube().intersects(obj)) return 0; // door blocking room boundary
				continue; // ignore
			}
			if (!door_opens_inward(door, room)) continue; // or opens into the adjacent room, ignore
			
			if (allow_block_door) {
				// check current position of open door; ignore closed position; if the door is closed later, it may intersect the object
				if (get_door_bounding_cube(door).intersects(obj)) return 0;
			}
			else if (is_cube_close_to_door(obj, 0.0, 1, door, door.get_check_dirs(), door.open_dir, allow_block_door)) return 0;
		} // for dix
	} // for door_stacks
	if (check_stairs) {
		cube_t obj_exp(obj);
		obj_exp.expand_by_xy(0.25*get_wall_thickness()); // add a bit of extra padding to account for the railing thickness extending outside the stairs bcube (approx)
		if (has_bcube_int(obj_exp, interior->stairwells)) return 0;
		if (has_mall() && interior->mall_info->ent_stairs.intersects(obj_exp)) return 0;
	}
	if (has_bcube_int(obj, interior->elevators) || has_bcube_int(obj, interior->escalators)) return 0;
	if (overlaps_or_adj_int_window(obj)) return 0;
	return 1;
}

unsigned building_room_geom_t::allocate_dynamic_state() {
	unsigned const ix(obj_dstate.size());
	obj_dstate.push_back(room_obj_dstate_t());
	return ix;
}
room_obj_dstate_t &building_room_geom_t::get_dstate(room_object_t const &obj) {
	assert(obj.has_dstate());
	assert(obj.obj_id < obj_dstate.size());
	return obj_dstate[obj.obj_id];
}

bool is_blocking_obj_on_top_surface(room_object_t const &o) { // objects on tables, counters, desks, etc.
	return (o.type == TYPE_PLANT || o.type == TYPE_KEYBOARD || o.is_a_drink() || o.type == TYPE_MWAVE || is_ball_type(o.type) || o.type == TYPE_PLATE ||
		o.type == TYPE_LAPTOP || o.type == TYPE_PAN || o.type == TYPE_VASE || o.type == TYPE_URN || o.type == TYPE_MONITOR || o.type == TYPE_LAMP ||
		o.type == TYPE_CUP || o.type == TYPE_TOASTER || o.type == TYPE_SILVER || o.type == TYPE_PIZZA_BOX || o.type == TYPE_PLANT_MODEL || o.type == TYPE_CONF_PHONE ||
		o.type == TYPE_HARDHAT || o.type == TYPE_TOPHAT || o.type == TYPE_COMP_MOUSE || o.type == TYPE_VIS_PHONE || o.type == TYPE_HANDGUN || o.type == TYPE_JAR ||
		o.type == TYPE_FOOD_TUB || o.type == TYPE_MILK || o.type == TYPE_LAVALAMP || o.type == TYPE_FOOD_TRAY || o.type == TYPE_CARD_DECK || o.type == TYPE_CASHREG ||
		o.type == TYPE_APPLE || o.type == TYPE_BANANA || o.type == TYPE_CANDLE || o.type == TYPE_FLASHLIGHT || o.type == TYPE_ALARM_CLK);
}
bool can_place_on_object(room_object_t const &obj, point const &pos, float radius, float z_bias, float start_zval, float &zval) {
	if (!obj.can_place_onto() && obj.type != TYPE_RUG) return 0; // can't place on this object type
	if (!obj.contains_pt_xy(pos)) return 0; // center of mass not contained
	cube_t c(obj);

	if (obj.type == TYPE_BED) {
		cube_t cubes[6]; // frame, head, foot, mattress, pillow, legs_bcube
		get_bed_cubes(obj, cubes);
		if (!cubes[3].contains_pt_xy(pos)) return 0; // check again
		if (cubes[1].contains_pt_xy_exp(pos, radius) || cubes[2].contains_pt_xy_exp(pos, radius)) return 0; // intersects the head or foot, skip
		c = cubes[3]; // mattress
	}
	if (c.z2() < zval || c.z2() > start_zval) return 0; // below the floor or above the object's starting position; maybe can place under this object

	if (obj.shape == SHAPE_CYLIN) {
		if (!dist_xy_less_than(pos, obj.get_cube_center(), obj.get_radius())) return 0; // round table
	}
	else {assert(obj.shape != SHAPE_SPHERE);} // SHAPE_CUBE, SHAPE_TALL, SHAPE_SHORT are okay; others don't make sense
	zval = c.z2() + z_bias; // place on top of this object
	return 1;
}

bool building_t::get_zval_for_pool_bottom(point const &pos, float &zval) const {
	if (!has_pool()) return 0;
	indoor_pool_t const &pool(interior->pool);
	if (!pool.contains_pt_xy(pos)) return 0;
	room_t const &pool_room(get_room(pool.room_ix));
	if (pos.z > pool_room.z2() || pos.z < pool.z1()) return 0;
	zval = pool.z1(); // start on the bottom of the pool
	// if the room geom hasn't been generated yet, we can't determine pool depth;
	// but we still need this for AI updates, so return the bottom of the pool ignoring the stairs and ramp
	if (!has_room_geom()) return 1;
	vect_room_object_t const &objs(interior->room_geom->objs);
	unsigned const pr_ix(interior->room_geom->pool_ramp_obj_ix), ps_six(interior->room_geom->pool_stairs_start_ix);

	if (pr_ix > 0) { // pool has a ramp on the bottom
		assert(pr_ix+1 < objs.size()); // must have ramp and upper surface
		room_object_t const &ramp(objs[pr_ix]), &upper(objs[pr_ix+1]);
		assert(ramp .type == TYPE_POOL_TILE && ramp .shape == SHAPE_ANGLED);
		assert(upper.type == TYPE_POOL_TILE && upper.shape == SHAPE_CUBE);

		if (upper.contains_pt_xy(pos)) {zval = upper.z2();} // on upper surface
		else if (ramp.contains_pt_xy(pos)) { // on the ramp
			float const t(CLIP_TO_01((pos[ramp.dim] - ramp.d[ramp.dim][0])/ramp.get_length()));
			zval = ramp.z1() + ramp.dz()*(ramp.dir ? t : (1.0-t));
		}
	}
	if (ps_six > 0) { // check for stairs; should always be true
		assert(ps_six < objs.size());
		assert(objs[ps_six].type == TYPE_STAIR);

		for (auto i = objs.begin()+ps_six; i != objs.end(); ++i) {
			if (i->type != TYPE_STAIR) break; // done with stairs
			if (i->contains_pt_xy(pos)) {max_eq(zval, i->z2()); break;} // can only be on one stair
		}
	}
	return 1;
}
bool building_t::get_zval_of_floor(point const &pos, float radius, float &zval) const {
	if (!interior) return 0; // error?
	cube_t cur_bcube;
	cur_bcube.set_from_sphere(pos, radius);
	if (!bcube.contains_cube_xy(cur_bcube) && !interior->basement_ext_bcube.contains_cube(cur_bcube)) return 0; // not contained/too close to walls
	if (get_zval_for_pool_bottom(pos, zval)) return 1; // on the bottom of the pool
	float const floor_spacing(get_window_vspace()), z2_test_val(pos.z - floor_spacing);
	float floor_zval(0.0), cont_area(0.0);

	for (cube_t const &f : interior->floors) { // blood/rats/books/etc. can only be placed on floors
		if (pos.z < f.z2() || z2_test_val > f.z2() || !f.intersects_xy(cur_bcube)) continue; // wrong floor, or no overlap
		float const z(f.z2() + 1.5*get_flooring_thick()); // slightly above rugs and flooring
		if (f.contains_cube_xy(cur_bcube)) {zval = z; return 1;} // contained, done
		if (cont_area > 0.0 && z != floor_zval) continue; // different height, skip (or fail?)
		accumulate_shared_xy_area(cur_bcube, f, cont_area);
		floor_zval = z;
	} // for f
	if (cont_area > 0.99*cur_bcube.get_area_xy()) {zval = floor_zval; return 1;} // contained, done

	if (has_room_geom()) { // check glass floors as well; no cont_area logic here
		for (cube_t const &f : interior->room_geom->glass_floors) {
			if (pos.z < f.z2() || z2_test_val > f.z2() || !f.contains_cube_xy(cur_bcube)) continue; // wrong floor, or not contained
			zval = (f.z2() + 0.5*get_flooring_thick()); // no rugs or flooring
			return 1;
		}
	}
	return 0; // no suitable floor found
}
bool building_t::get_zval_for_obj_placement(point const &pos, float radius, float &zval, bool add_z_bias) const {
	if (!has_room_geom()) return 0; // error?
	float const start_zval(pos.z);
	if (!get_zval_of_floor(pos, radius, zval)) return 0; // if there's no floor, then there's probably no object to place on either

	for (unsigned d = 0; d < 2; ++d) { // check walls
		for (cube_t const &wall : interior->walls[d]) {
			if (pos.z > wall.z1() && pos.z < wall.z2() && sphere_cube_intersect(pos, radius, wall)) return 0; // intersects a wall, can't place here
		}
	}
	float const z_bias(add_z_bias ? 0.0005*get_window_vspace() : 0.0); // maybe add a tiny bias to prevent z-fighting
	auto objs_end(interior->room_geom->objs.end()); // must include stairs and elevators, which means we have to check all objects
	bool is_placed_on_obj(0);

	for (auto i = interior->room_geom->objs.begin(); i != objs_end; ++i) {
		if (can_place_on_object(*i, pos, radius, z_bias, start_zval, zval)) { // can place on this object
			is_placed_on_obj = 1; // Note: any object placed on top of this object will be added/seen after it
			continue;
		}
		if (is_placed_on_obj && is_blocking_obj_on_top_surface(*i)) {} // check it; skips the code below
		else if (!i->is_floor_collidable()) continue; // ignore
		if (!sphere_cube_intersect(pos, radius, *i) && !(i->contains_pt_xy(pos) && pos.z > i->z1() && zval < i->z2())) continue; // no intersection, including vertical line
		if (i->type == TYPE_RAMP && interior->ignore_ramp_placement && zval >= ground_floor_z1)         continue; // ignore ramp if placed above
		if (i->is_round() && !dist_xy_less_than(pos, i->get_cube_center(), (i->get_radius() + radius))) continue; // round object (approx)
		return 0; // object in the way, can't place here
	} // for i
	for (room_object_t const &o : interior->room_geom->expanded_objs) { // check books, etc.
		if (!o.can_place_onto() || !o.contains_pt_xy(pos) || o.z2() < zval || o.z2() > start_zval) continue; // not a valid placement
		zval = o.z2() + z_bias; // place on top of this object
	}
	for (door_t const &door : interior->doors) { // check for door intersection
		if (!door.open && sphere_cube_intersect(pos, radius, door.get_true_bcube())) return 0; // blocked by closed door (open doors are more difficult)
	}
	return 1;
}

