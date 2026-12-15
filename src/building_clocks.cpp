// 3D World - Building Analog and Digital Wall Clocks
// by Frank Gennari 11/30/2023

#include "3DWorld.h"
#include "function_registry.h"
#include "buildings.h"
#include "city_model.h" // for object_model_loader_t
#include "scenery.h" // for s_plant
#include "openal_wrap.h"
#include <ctime>

extern int frame_counter;
extern double tfticks;
extern object_model_loader_t building_obj_model_loader;
extern building_t const *player_building;

colorRGBA apply_light_color(room_object_t const &o);


struct clock_time_t {
	unsigned hours=0, mins=0, secs=0;
	int last_update_frame=-1;

	void update(bool use_12_hours=1) {
		if (last_update_frame == frame_counter) return; // already valid, since we're only using second resolution and the frame time should be less than a second
		last_update_frame = frame_counter;
		std::time_t const cur_time(std::time(nullptr)); // get the current time point
		std::tm const cal_time(*std::localtime(std::addressof(cur_time)));
		hours = cal_time.tm_hour;
		mins  = cal_time.tm_min;
		secs  = cal_time.tm_sec;
		if (use_12_hours) {hours = hours % 12;} // convert 24h => 12h
		if (hours == 0  ) {hours = 12;}
	}
	bool operator==(clock_time_t const &c) const {return (secs == c.secs && mins == c.mins && hours == c.hours);}
	void print_time() const {cout << hours << ":" << mins << ":" << secs << endl;}
};

clock_time_t cur_clock_time;

bool check_clock_time() { // returns true if time has moved at least a second since the last call (should be last frame)
	clock_time_t const prev_clock_time(cur_clock_time);
	cur_clock_time.update();
	return !(cur_clock_time == prev_clock_time);
}

/*
  a
f   b
  g
e   c
  d
*/
void add_display_digit(rgeom_mat_t &mat, cube_t const &face, colorRGBA const &on_color, colorRGBA const &off_color, unsigned number, bool dim, bool dir, bool ddir) {
	float const height(face.dz()), swidth((ddir ? -1.0 : 1.0)*face.get_sz_dim(!dim)); // signed width
	float const bar_to_gap(4.0), gap_dz(height/(2*bar_to_gap + 3)), gap_dx(swidth/(bar_to_gap + 2)), bar_dz(bar_to_gap*gap_dz), bar_dx(bar_to_gap*gap_dx);
	float const z2(face.z1() + gap_dz), z3(z2 + bar_dz), z4(z3 + gap_dz), z5(z4 + bar_dz), x2(face.d[!dim][ddir] + gap_dx), x3(x2 + bar_dx);
	cube_t a(face), b(face), c(face), d(face), e(face), f(face), g(face);
	d.z2() = e.z1() = c.z1() = z2;
	e.z2() = c.z2() = g.z1() = z3;
	g.z2() = f.z1() = b.z1() = z4;
	f.z2() = b.z2() = a.z1() = z5;
	e.d[!dim][!ddir] = f.d[!dim][!ddir] = a.d[!dim][ ddir] = d.d[!dim][ ddir] = g.d[!dim][ ddir] = x2;
	b.d[!dim][ ddir] = c.d[!dim][ ddir] = a.d[!dim][!ddir] = d.d[!dim][!ddir] = g.d[!dim][!ddir] = x3;
	cube_t const segs[7] = {a, b, c, d, e, f, g};
	assert(number < 18);
	//                                  0     1     2     3     4     5     6     7     8     9     A     b     C     d     E     F     p    -
	unsigned const num_to_segs[18] = {0x3F, 0x06, 0x5B, 0x4F, 0x66, 0x6D, 0x7D, 0x07, 0x7F, 0x6F, 0x77, 0x7C, 0x39, 0x5E, 0x79, 0x71, 0x73, 0x00}; // hex + 'p' + empty
	unsigned const seg_mask(num_to_segs[number]), skip_faces(get_face_mask(dim, dir));

	for (unsigned n = 0; n < 7; ++n) {
		colorRGBA const &color((seg_mask & (1 << n)) ? on_color : off_color);
		mat.add_cube_to_verts_untextured(segs[n], color, skip_faces); // only draw front face
	}
}
void add_display_digit_pair(rgeom_mat_t &mat, cube_t const &face, colorRGBA const &on_color, colorRGBA const &off_color,
	unsigned number, bool dim, bool dir, bool ddir, bool skip_leading_zero)
{
	float const width(face.get_sz_dim(!dim)), space(0.2*width), digit_width(0.5*(width - space));
	cube_t digits[2] = {face, face};
	digits[0].d[!dim][1] = face.d[!dim][0] + digit_width; // left /tens digit
	digits[1].d[!dim][0] = face.d[!dim][1] - digit_width; // right/ones digit
	assert(number < 100); // must fit in 2 digits
	unsigned const nums[2] = {(number / 10), (number % 10)}; // tens, ones
	
	for (unsigned d = 0; d < 2; ++d) {
		bool const skip(skip_leading_zero && d == 0 && nums[d] == 0); // if skipping leading zero, use off color for all digits
		add_display_digit(mat, digits[bool(d) ^ ddir], (skip ? off_color : on_color), off_color, nums[d], dim, dir, ddir);
	}
}
void add_display_colon(rgeom_mat_t &mat, cube_t const &face, colorRGBA const &color, bool dim, bool dir) {
	float const width(face.get_sz_dim(!dim)), shrink(0.35*width), inner_width(width - 2*shrink); // colon occupies the middle 50%
	cube_t face_inner(face);
	face_inner.expand_in_dim(2,    -shrink);
	face_inner.expand_in_dim(!dim, -shrink);
	cube_t dots[2] = {face_inner, face_inner};
	dots[0].z2() = face_inner.z1() + inner_width; // bottom dot
	dots[1].z1() = face_inner.z2() - inner_width; // top    dot
	unsigned const skip_faces(get_face_mask(dim, dir));
	for (unsigned d = 0; d < 2; ++d) {mat.add_cube_to_verts_untextured(dots[d], color, skip_faces);} // only draw front face
}

// hand_pos is the position around the clock from 0.0 at 12:00 to 1.0 clockwise
void add_clock_hand(rgeom_mat_t &mat, point const &center, float length, float stub_len, float width, float hand_pos, bool dim, bool dir) {
	// start with a vertical quad, then rotate into place
	float const bot_hwidth(0.5*width), top_hwidth(0.2*bot_hwidth), angle(TWO_PI*hand_pos);
	point pts[6]; // start at the origin
	pts[0].z = pts[1].z =  -stub_len; // zbot
	pts[2].z = pts[5].z = 0.2*length; // zmid
	pts[3].z = pts[4].z =     length; // ztop
	pts[0][!dim] = pts[5][!dim] = -bot_hwidth;
	pts[1][!dim] = pts[2][!dim] =  bot_hwidth;
	pts[3][!dim] =  top_hwidth;
	pts[4][!dim] = -top_hwidth;
	vector3d const rot_axis(vector_from_dim_dir(dim, dir));
	rotate_vector3d_multi(rot_axis, angle, pts, 6);
	norm_comp const normal(rot_axis);
	color_wrapper const cw(BLACK);
	float const ts[6] = {0.0, 1.0, 1.0, 1.0, 0.0, 0.0}, tt[6] = {0.0, 0.0, 0.5, 1.0, 1.0, 0.5};
	unsigned const vix(mat.itri_verts.size());
	for (unsigned n = 0; n < 6; ++n) {mat.itri_verts.emplace_back((pts[n] + center), normal, ts[n], tt[n], cw);}
	unsigned ixs[12] = {0,1,2, 0,2,5, 5,2,3, 5,3,4}; // 4 triangles
	if (dim ^ dir ^ 1) {reverse(ixs, ixs+12);} // use correct winding order
	for (unsigned n = 0; n < 12; ++n) {mat.indices.push_back(vix + ixs[n]);}
}

void building_room_geom_t::add_clock(room_object_t const &c, bool add_dynamic) {
	if (add_dynamic) {check_clock_time();} // may be needed for the first frame a clock is visible when the seconds haven't yet changed

	if (c.item_flags & 1) { // digital clock
		if (add_dynamic) {
			colorRGBA const on_color((c.is_house() && (c.obj_id & 1)) ? GREEN : RED), off_color(on_color*0.05);
			cube_t face(c);
			face.expand_in_dim(!c.dim, -0.1*c.get_width ());
			face.expand_in_dim(2,      -0.1*c.get_height());
			face.d[c.dim][0] = face.d[c.dim][1] = c.d[c.dim][c.dir] + (c.dir ? 1.0 : -1.0)*0.1*c.get_depth(); // move out a bit from the front
			tid_nm_pair_t tp; // unshadowed
			tp.emissive = 1.0;
			rgeom_mat_t &mat(get_material(tp, 1)); // dynamic
			// format is HH:MM:SS ; colon_sz includes the spaces between digits and colons
			bool const ddir(c.dim ^ c.dir ^ 1), show_seconds(!c.is_house());
			unsigned const num_digits(2 + show_seconds), num_colons(1 + show_seconds);
			float const digit_to_colons_sz(3.5);
			float const colon_sz((ddir ? -1.0 : 1.0)*face.get_sz_dim(!c.dim)/(num_digits*digit_to_colons_sz + num_colons)), digit_sz(digit_to_colons_sz*colon_sz);
			float const he(face.d[!c.dim][ddir] + digit_sz), ms(he + colon_sz), me(ms + digit_sz), ss(me + colon_sz);
			cube_t dh(face), dm(face), ds(face), chm(face), cms(face); // digits, colons
			dh .d[!c.dim][!ddir] = chm.d[!c.dim][ddir] = he;
			chm.d[!c.dim][!ddir] = dm .d[!c.dim][ddir] = ms;
			dm .d[!c.dim][!ddir] = cms.d[!c.dim][ddir] = me;
			cms.d[!c.dim][!ddir] = ds .d[!c.dim][ddir] = ss;
			bool const show_colons(!show_seconds || (cur_clock_time.secs & 1)); // alternate each second
			colorRGBA const &colon_color(show_colons ? on_color : off_color);
			add_display_digit_pair(mat, dh, on_color, off_color, cur_clock_time.hours, c.dim, c.dir, ddir, 1);
			add_display_colon(mat, chm, colon_color, c.dim, c.dir);
			add_display_digit_pair(mat, dm, on_color, off_color, cur_clock_time.mins,  c.dim, c.dir, ddir, 0);

			if (show_seconds) {
				add_display_colon(mat, cms, colon_color, c.dim, c.dir);
				add_display_digit_pair(mat, ds, on_color, off_color, cur_clock_time.secs,  c.dim, c.dir, ddir, 0);
			}
		}
		else {
			unsigned skip_faces(0);
			if (c.flags & RO_FLAG_ADJ_BOT) {skip_faces = EF_Z1;} // on a surface; skip the bottom face
			else {skip_faces = ~get_face_mask(c.dim, !c.dir);} // on the wall; skip the back face
			get_untextured_material(1, 0, 1).add_cube_to_verts_untextured(c, apply_light_color(c), skip_faces); // shadowed, small
		}
	}
	else { // analog clock
		float const radius(0.5*c.dz());
		point center(c.get_cube_center());
		center[c.dim] = c.d[c.dim][c.dir];

		if (add_dynamic) {
			float const second_pos(cur_clock_time.secs/60.0), minute_pos((cur_clock_time.mins + second_pos)/60.0), hour_pos((cur_clock_time.hours + minute_pos)/12.0); // [0.0, 1.0]
			float const step_dist((c.dir ? 1.0 : -1.0)*0.1*c.get_depth());
			rgeom_mat_t& mat(get_untextured_material(0, 1)); // unshadowed, dynamic
			center[c.dim] += step_dist;
			add_clock_hand(mat, center, 0.56*radius, 0.1*radius, 0.06*radius, hour_pos,   c.dim, c.dir); // hour   hand
			center[c.dim] += step_dist;
			add_clock_hand(mat, center, 0.86*radius, 0.1*radius, 0.06*radius, minute_pos, c.dim, c.dir); // minute hand
			center[c.dim] += step_dist;
			add_clock_hand(mat, center, 0.88*radius, 0.2*radius, 0.03*radius, second_pos, c.dim, c.dir); // second hand
		}
		else {
			get_untextured_material(1, 0, 1).add_ortho_cylin_to_verts(c, apply_light_color(c), c.dim, 0, 0); // shadowed, small; draw sides only
			rgeom_mat_t& face_mat(get_material(tid_nm_pair_t(get_texture_by_name("interiors/clock_face.png"), 1.0, 1), 0, 1)); // shadows, small
			vector3d const face_dir(vector_from_dim_dir(c.dim, c.dir));
			bool const swap_txy(1), inv_ts(c.dir ^ c.dim), inv_tt(c.dir ^ c.dim ^ 1);
			face_mat.add_disk_to_verts(center, radius, face_dir, WHITE, swap_txy, inv_ts, inv_tt); // always white
		}
	}
}

void building_t::add_clock(cube_t const &clock, unsigned room_id, float tot_light_amt, bool dim, bool dir, bool digital, colorRGBA const *custom_color) {
	assert(has_room_geom());
	colorRGBA const &color(custom_color ? *custom_color : (digital ? BLACK : WHITE));
	room_object_t obj(clock, TYPE_CLOCK, room_id, dim, dir, RO_FLAG_NOCOLL, tot_light_amt, (digital ? SHAPE_CUBE : SHAPE_CYLIN), color);
	if (digital) {obj.item_flags = 1;}
	interior->room_geom->objs.push_back(obj);
	interior->room_geom->have_clock = 1; // flag so that we know to update the draw state
}

void building_t::add_clock_to_cube(cube_t const &c, float zval, unsigned room_id, float tot_light_amt, bool dim, bool dir, bool digital) {
	float const window_vspacing(get_window_vspace()), place_pos(c.get_center_dim(!dim)), clock_z1(zval + 0.6*window_vspacing);
	float const clock_height((digital ? 0.08 : 0.25)*window_vspacing), clock_width((digital ? 4.0 : 1.0)*clock_height), clock_depth(0.08*clock_width);
	cube_t clock;
	set_cube_zvals(clock, clock_z1, clock_z1+clock_height);
	set_wall_width(clock, place_pos, 0.5*clock_width, !dim);
	float const wall_pos(c.d[dim][dir]);
	clock.d[dim][!dir] = wall_pos;
	clock.d[dim][ dir] = wall_pos + (dir ? 1.0 : -1.0)*clock_depth;
	add_clock(clock, room_id, tot_light_amt, dim, dir, digital);
}

void building_t::add_nightstand_clock(unsigned nightstand_obj_id, room_object_t const &bed, rand_gen_t &rgen) {
	vect_room_object_t &objs(interior->room_geom->objs);
	assert(nightstand_obj_id < objs.size());
	room_object_t const &ns(objs[nightstand_obj_id]);
	assert(ns.type == TYPE_NIGHTSTAND);
	if (ns.flags & RO_FLAG_ADJ_TOP) return; // nightstand already has an object on it
	vector3d const bed_dir(bed.get_cube_center() - ns.get_cube_center());
	bool dim(fabs(bed_dir.x) < fabs(bed_dir.y)), dir(bed_dir[dim] > 0.0); // facing the bed
	if (fabs(bed_dir[dim]) > 1.5*bed.get_length()) {dim = ns.dim; dir = ns.dir;} // too far from the bed, face toward the nightstand open drawers
	vector2d const ns_sz(ns.get_size_xy()), center(ns.xc(), ns.yc());
	float const dsign(dir ? 1.0 : -1.0);
	cube_t clock;

	if (building_obj_model_loader.is_model_valid(OBJ_MODEL_ALARM_CLK) && rgen.rand_bool()) { // analog alarm clock model
		vector3d const sz(building_obj_model_loader.get_model_world_space_size(OBJ_MODEL_ALARM_CLK)); // D, W, H
		float const height(0.33*ns.dz()), hdepth(0.5*height*sz.x/sz.z), hwidth(0.5*height*sz.y/sz.z);
		float const depth_rand(0.25*(ns_sz[dim] - 2.0*hdepth));
		float side_shift(0.0);
		// if bed to side of nightstand, shift toward the front away from the wall
		if (dim != ns.dim) {side_shift = (ns.dir ? 1.0 : -1.0)*max(0.0f, rgen.rand_uniform(0.5, 1.0)*(0.5f*ns_sz[!dim] - hwidth));}
		set_cube_zvals(clock, ns.z2(), (ns.z2() + height));
		set_wall_width(clock, (center[!dim] + side_shift), hwidth, !dim);
		set_wall_width(clock, (center[ dim] + depth_rand*(rgen.signed_rand_float() + dsign)), hdepth, dim); // shift forward
		objs.emplace_back(clock, TYPE_ALARM_CLK, ns.room_id, dim, dir, RO_FLAG_NOCOLL, ns.light_amt, SHAPE_CUBE, WHITE); // cube or horizontal cylinder?
	}
	else { // digital clock
		float const clock_width(min(0.11f*get_window_vspace(), 0.8f*ns_sz.get_min_val())), clock_height(0.42*clock_width), clock_depth(0.2*clock_width);
		float const width_rand(0.4*(ns_sz[!dim] - clock_width)), depth_rand(0.25*(ns_sz[dim] - clock_depth));
		set_cube_zvals(clock, ns.z2(), (ns.z2() + clock_height));
		set_wall_width(clock, (center[!dim] + width_rand* rgen.signed_rand_float()),          0.5*clock_width, !dim);
		set_wall_width(clock, (center[ dim] + depth_rand*(rgen.signed_rand_float() + dsign)), 0.5*clock_depth,  dim); // shift forward
		add_clock(clock, ns.room_id, ns.light_amt, dim, dir, 1); // digital=1; should we pass in a custom color?
		objs.back().flags |= (RO_FLAG_ADJ_BOT | RO_FLAG_IS_HOUSE); // flag as being on top of an object so that the back is drawn but not the bottom, and in house
		set_obj_id(objs); // sets color
	}
	objs[nightstand_obj_id].flags |= RO_FLAG_ADJ_TOP; // flag this object as having something on it
}

// type: 0=analog, 1=digital, 2=random
void building_t::add_clock_to_room_wall(rand_gen_t &rgen, room_t const &room, float zval, unsigned room_id, float tot_light_amt, unsigned objs_start, int type) {
	bool const digital((type <= 1) ? (type == 1) : rgen.rand_bool());
	float const floor_spacing(get_window_vspace()), clock_height((digital ? 0.08 : 0.16)*floor_spacing), clock_z1(zval + get_floor_ceil_gap() - 1.4*clock_height);
	float const clock_width((digital ? 4.0 : 1.0)*clock_height), clock_depth((digital ? 0.05 : 0.08)*clock_width);
	cube_t const place_area(get_room_wall_bounds(room));
	cube_t clock;
	set_cube_zvals(clock, clock_z1, clock_z1+clock_height);

	for (unsigned n = 0; n < 10; ++n) { // 10 attempts
		bool const dim(rgen.rand_bool());
		bool dir(0);

		if (is_industrial()) {
			dir = (room.d[dim][0] == get_industrial_area().d[dim][0]); // interior wall
		}
		else {
			dir = rgen.rand_bool();
			if (classify_room_wall(room, zval, dim, dir, 0) == ROOM_WALL_EXT) {dir ^= 1;}
			if (classify_room_wall(room, zval, dim, dir, 0) == ROOM_WALL_EXT) continue; // shouldn't happen
		}
		float const edge_space(max(1.5*clock_width, 0.25*room.get_sz_dim(!dim))); // somewhat centered
		float const lo(place_area.d[!dim][0] + edge_space), hi(place_area.d[!dim][1] - edge_space);
		if (lo >= hi) continue; // wall too short
		float const dsign(dir ? -1.0 : 1.0), wall_pos(place_area.d[dim][dir]);
		set_wall_width(clock, rgen.rand_uniform(lo, hi), 0.5*clock_width, !dim);
		clock.d[dim][ dir] = wall_pos;
		clock.d[dim][!dir] = wall_pos + dsign*clock_depth;
		cube_t tc(clock);
		tc.d[dim][!dir] += dsign*0.5*floor_spacing; // add clearance
		tc.z1() -= 0.1*floor_spacing; // add some clearance to the bottom
		if (overlaps_obj_or_placement_blocked(tc, room, objs_start) || overlaps_or_adj_int_window(tc)) continue;
		add_clock(clock, room_id, tot_light_amt, dim, !dir, digital);
		break; // success
	} // for n
}

class alarm_clock_manager_t {
	unsigned clock_obj_id=0; // 0 should never be a valid object id for a clock
	double ring_start_time=0.0, ring_stop_time=0.0;
	building_t const *cur_bldg=nullptr;

	bool enabled() const {return (clock_obj_id > 0 && ring_start_time > 0.0);}

	void clear() {
		clock_obj_id    = 0;
		ring_start_time = ring_stop_time = 0.0;
		stop_playing_sound(SOUND_ALARM_CLK);
	}
	room_object_t const &get_clock() const {
		assert(player_building);
		assert(clock_obj_id > 0);
		return player_building->get_room_object_by_index(clock_obj_id);
	}
public:
	void next_frame() {
		if (player_building == nullptr || player_building != cur_bldg) {clear(); return;} // building change or no building
		if (!enabled()) return;
		if (tfticks < ring_start_time) return; // not ready to ring
		room_object_t const &clock(get_clock());
		if (clock.type != TYPE_ALARM_CLK) {clear(); return;} // taken by the player, etc.

		if (ring_stop_time == 0.0) { // ring for 12s (the length of the audio clip)
			gen_sound_thread_safe(SOUND_ALARM_CLK, clock.get_cube_center());
			ring_stop_time = tfticks + 12.0*TICKS_PER_SECOND;
		}
		else if (tfticks > ring_stop_time) {clear(); return;} // done ringing
		register_building_sound(player_building->local_to_camera_space(clock.get_cube_center()), 2.0); // ringing at high volume
	}
	void set_clock(unsigned obj_id) {
		if (ring_stop_time > 0) return; // already ringing
		if (!enabled() || obj_id != clock_obj_id) {clear();} // new clock, etc.
		cur_bldg = player_building;
		clock_obj_id = obj_id;
		assert(get_clock().type == TYPE_ALARM_CLK);
		increase_time_by(enabled() ? 1.0 : 2.0); // 2.0s initial + 1s per wind
	}
	void increase_time_by(float secs) { // start or extend
		assert(secs > 0.0);
		ring_start_time = max(ring_start_time, tfticks) + secs*TICKS_PER_SECOND;
		gen_sound_thread_safe(SOUND_WIND_UP, get_clock().get_cube_center());
	}
	float get_remaining_time() const {return (enabled() ? max((ring_start_time - tfticks), 0.0)/TICKS_PER_SECOND : 0.0);} // in seconds
	bool is_ringing() const {return (enabled() && ring_stop_time > 0 && tfticks < ring_stop_time);}
};
alarm_clock_manager_t alarm_clock_manager;

void set_alarm_clock(unsigned obj_id) {alarm_clock_manager.set_clock(obj_id);}
void alarm_clock_next_frame()         {alarm_clock_manager.next_frame();}
float get_alarm_clock_time () {return  alarm_clock_manager.get_remaining_time();}
bool is_alarm_clock_ringing() {return  alarm_clock_manager.is_ringing();}

// [G], [digit], [digit digit], or [{B, P}, digit]
void elevator_floor_to_7seg_digit_pair(string const &str, rgeom_mat_t &mat, cube_t const &face, colorRGBA const &color, bool dim, bool dir, bool ddir) {
	colorRGBA const off_color(color*0.05);

	if (str.size() == 1) { // single integer digit
		char const c(str[0]);
		unsigned n(0);
		if      (c >= '0' && c <= '9') {n = (c - '0');} // digit
		else if (c == 'G' || c == '0') {n = 0;} // ground floor; show as 0?
		else {assert(0);}
		add_display_digit(mat, face, color, off_color, n, dim, dir, ddir);
	}
	else if (str.size() == 2) { // double digit or letter + digit
		char const c1(str[0]), c2(str[1]);
		assert(c2 >= '0' && c2 <= '9'); // second char must be a digit
		unsigned n1(0), n2(c2 - '0');
		if      (c1 >= '0' && c1 <= '9') {n1 = (c1 - '0');} // digit
		else if (c1 == 'B' || c1 == 'b') {n1 = 11;} // hex 'b' for basement
		else if (c1 == 'P' || c1 == 'p') {n1 = 16;} // 'p' for parking
		else if (c1 == ' ')              {n1 = 17;} // empty
		else {assert(0);}
		float const center(face.get_center_dim(!dim)), width(face.get_sz_dim(!dim)), gap((ddir ? 1.0 : -1.0)*0.08*width);
		cube_t face1(face), face2(face); // split in half
		face1.d[!dim][!ddir] = center + gap;
		face2.d[!dim][ ddir] = center - gap;
		add_display_digit(mat, face1, color, off_color, n1, dim, dir, ddir);
		add_display_digit(mat, face2, color, off_color, n2, dim, dir, ddir);
	}
	else {
		cout << "Wrong number of elevator floor digits: " << str << endl;
		assert(0);
	}
}


