// 3D World - City Object Placement Header
// by Frank Gennari
// 08/14/21

#pragma once

#include "city.h"

void disable_hemi_lighting_pre_post(draw_state_t &dstate, bool shadow_only, bool is_post);

struct textured_mat_t {
	bool has_alpha_mask=0;
	int tid=-1, nm_tid=-1;
	colorRGBA color, map_color;
	string tex_name, nm_tex_name;

	textured_mat_t(string const &tn, string const &nm_tn, bool ham, colorRGBA const &c, colorRGBA const &mc) :
		has_alpha_mask(ham), color(c), map_color(mc), tex_name(tn), nm_tex_name(nm_tn) {}
	colorRGBA get_avg_color() const {return ((tid >= 0) ? texture_color(tid) : map_color).modulate_with(color);} // for overhead map
	void pre_draw (bool shadow_only);
	void post_draw(bool shadow_only);
};
struct plot_divider_type_t : public textured_mat_t {
	bool is_occluder;
	float wscale, hscale, tscale; // width, height, and texture scales
	plot_divider_type_t(string const &tn, string const &nm_tn, float ws, float hs, float ts, bool ic, bool ham, colorRGBA const &c, colorRGBA const &mc) :
		textured_mat_t(tn, nm_tn, ham, c, mc), is_occluder(ic), wscale(ws), hscale(hs), tscale(ts) {}
};
enum {DIV_WALL=0, DIV_FENCE, DIV_HEDGE, DIV_CHAINLINK, DIV_HOUSE_WALL, DIV_NUM_TYPES}; // types of plot dividers, with end terminator; must match plot_divider_types[]
enum {POOL_DECK_WOOD=0, POOL_DECK_CONCRETE, NUM_POOL_DECK_TYPES};
unsigned const NUM_POOL_DECK_PASSES(NUM_POOL_DECK_TYPES + 2); // {deck types}, roof, pillars

struct city_draw_qbds_t {
	quad_batch_draw qbd, emissive_qbd;
	quad_batch_draw_untex untex_qbd, untex_spec_qbd;
	bool empty() const {return (qbd.empty() && untex_qbd.empty() && untex_spec_qbd.empty() && emissive_qbd.empty());}
	bool has_untex_verts() const {return (!untex_qbd.empty() || !untex_spec_qbd.empty());}
};

struct city_obj_t : public sphere_t {
	cube_t bcube;
	city_obj_t() {}
	city_obj_t(cube_t const &bcube_) : bcube(bcube_) {set_bsphere_from_bcube();}
	city_obj_t(point const &pos_, float radius_) : sphere_t(pos_, radius_) {}
	bool operator<(city_obj_t const &b) const {return (bcube.x1() < b.bcube.x1());} // sort by bcube x1
	bool draw_this_pass(unsigned draw_pass) const {return 1;}
	cube_t const &get_outer_bcube() const {return bcube;}
	float get_bsphere_radius(bool shadow_only) const {return radius;}
	float get_overlay_radius() const {return radius;} // for overhead map mode
	void set_bsphere_from_bcube() {*((sphere_t *)this) = bcube.get_bsphere(); assert(radius > 0.0);}
	void set_bcube_from_vcylin(point const &base, float height, float xy_radius);
	static void pre_draw (draw_state_t &dstate, bool shadow_only) {} // nothing to do
	static void post_draw(draw_state_t &dstate, bool shadow_only) {} // nothing to do
	cube_t get_bird_bcube() const {return bcube;}
	bool check_point_contains_xy(point const &p) const {return bcube.contains_pt_xy(p);}
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const; // default bcube coll, can override in derived class
	void translate_dim(unsigned dim, float v) {pos[dim] += v; bcube.translate_dim(dim, v);}
};

struct oriented_city_obj_t : public city_obj_t { // could almost use oriented_cube_t
	bool dim, dir;
	oriented_city_obj_t(bool dim_=0, bool dir_=0) : dim(dim_), dir(dir_) {}
	oriented_city_obj_t(cube_t const &bcube_, bool dim_=0, bool dir_=0) : city_obj_t(bcube_), dim(dim_), dir(dir_) {}
	oriented_city_obj_t(point const &pos_, float radius_, bool dim_=0, bool dir_=0) : city_obj_t(pos_, radius_), dim(dim_), dir(dir_) {}
	float get_length() const {return bcube.get_sz_dim( dim);}
	float get_depth () const {return bcube.get_sz_dim( dim);}
	float get_width () const {return bcube.get_sz_dim(!dim);}
	vector3d get_orient_dir() const;
};

struct model_city_obj_t : public oriented_city_obj_t {
	colorRGBA color=WHITE;
	float min_alpha=0.0;
	bool is_cylinder=0;

	model_city_obj_t(cube_t const &bcube_, bool dim_, bool dir_) : oriented_city_obj_t(bcube_, dim_, dir_) {}
	model_city_obj_t(point const &pos_, float height, bool dim_, bool dir_, unsigned model_id, bool is_cylinder_=0);
	virtual ~model_city_obj_t() {}
	virtual unsigned get_model_id() const = 0;
	virtual float get_xy_coll_radius() const {assert(is_cylinder); return 0.25*(bcube.dx() + bcube.dy());} // assume square-ish
	float get_overlay_radius() const {return model_city_obj_t::get_xy_coll_radius();} // for overhead map mode
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only, animation_state_t *anim_state=nullptr, bool set_smap_tile=0) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct multi_model_city_obj_t : public model_city_obj_t {
	unsigned full_model_id=0;
	multi_model_city_obj_t(point const &pos_, float height, bool dim_, bool dir_, unsigned model_id, unsigned model_select, bool is_cylinder_=0);
	virtual unsigned get_model_id() const {return full_model_id;}
};

struct bench_t : public oriented_city_obj_t {
	bench_t(point const &pos_, float radius_, bool dim_, bool dir_);
	cube_t get_bird_bcube() const;
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct tree_planter_t : public city_obj_t {
	tree_planter_t(point const &pos_, float radius_, float height) : city_obj_t(pos_, radius_) {set_bcube_from_vcylin(pos, height, radius);}
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct tree_dirt_t : public city_obj_t {
	tree_dirt_t(point const &pos_, float radius_, float height) : city_obj_t(pos_, radius_) {set_bcube_from_vcylin(pos, height, radius);}
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct trashcan_t : public city_obj_t {
	bool is_cylin;
	trashcan_t(point const &pos_, float radius_, float height, bool is_cylin_);
	bool draw_this_pass(unsigned pass_ix) const {return (is_cylin == (pass_ix == 1));}
	float get_cylin_radius() const {assert(is_cylin); return 0.5*bcube.dx();}
	//cube_t get_bird_bcube() const {} // custom, not single cube; handled during object placement
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct fire_hydrant_t : public city_obj_t {
	float cylin_radius;
	vector3d orient;
	fire_hydrant_t(point const &pos_, float radius_, float height, vector3d const &orient_);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct substation_t : public model_city_obj_t {
	substation_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_SUBSTATION;}
};

struct wfountain_t : public model_city_obj_t {
	wfountain_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_WFOUNTAIN;}
};

struct fountain_t : public multi_model_city_obj_t {
	fountain_t(point const &pos_, float height, unsigned model_select) :
		multi_model_city_obj_t(pos_, height, 0, 0, OBJ_MODEL_FOUNTAIN, model_select, 1) {} // dim=0, dir=0, is_cylinder=1
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only, animation_state_t *anim_state=nullptr, bool set_smap_tile=0) const;
};

struct statue_t : public multi_model_city_obj_t {
	statue_t(point const &pos_, float height, bool dim_, bool dir_, unsigned model_select) :
		multi_model_city_obj_t(pos_, height, dim_, dir_, OBJ_MODEL_STATUE, model_select, 0) {} // is_cylinder=0
};

struct divider_t : public oriented_city_obj_t {
	unsigned type=0, divider_ix=0, plot_ix=0, city_ix=0;
	uint8_t skip_dims=0, street_dir=0;
	bool ends_clipped=0, use_dir_for_birds=0;
	vect_cube_t ivy_avoid; // for house walls

	divider_t() {}
	divider_t(cube_t const &c, unsigned type_, bool dim_, bool dir_, bool ec, unsigned sd, unsigned dix, unsigned pix, unsigned cix, unsigned sdir=0, bool udb=0) :
		oriented_city_obj_t(c.get_cube_center(), c.get_bsphere_radius(), dim_, dir_), type(type_),
		divider_ix(dix), plot_ix(pix), city_ix(cix), skip_dims(sd), street_dir(sdir), ends_clipped(ec), use_dir_for_birds(udb) {bcube = c;}
	bool draw_this_pass(unsigned pass_ix) const {return (type == pass_ix || (pass_ix == DIV_NUM_TYPES && type == DIV_CHAINLINK));}
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct swimming_pool_t : public oriented_city_obj_t { // Note: dim and dir are used for the ladder and face toward the house
	colorRGBA color, wcolor; // wall color and water color
	bool above_ground, sloped;

	swimming_pool_t(cube_t const &c, colorRGBA const &color_, colorRGBA const &wcolor_, bool above_ground_, bool sloped_, bool dim_, bool dir_) :
		oriented_city_obj_t(c.get_cube_center(), c.get_bsphere_radius(), dim_, dir_), color(color_), wcolor(wcolor_), above_ground(above_ground_), sloped(sloped_) {bcube = c;}
	float get_radius      () const {assert(above_ground); return 0.5f*min(bcube.dx(), bcube.dy());}
	float get_ladder_depth() const {return 0.065*get_radius();}
	float get_water_zval  () const {return (bcube.z2() - (above_ground ? 0.1 : 0.06)*bcube.dz());}
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	bool update_depth_if_underwater(point const &p, float &depth) const;
	bool place_obj_on_water(point &obj_pos, float obj_radius, float submerge_amt, rand_gen_t &rgen) const;
};

struct pool_ladder_t : public model_city_obj_t { // for in-ground pools
	pool_ladder_t(cube_t const &bcube_, bool dim_, bool dir_) : model_city_obj_t(bcube_, dim_, dir_) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_POOL_LAD;}
};

struct deck_chair_t : public model_city_obj_t {
	deck_chair_t(cube_t const &bcube_, bool dim_, bool dir_) : model_city_obj_t(bcube_, dim_, dir_) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_DECK_CHAIR;}
};

struct pool_deck_t : public oriented_city_obj_t {
	unsigned mat_id;
	cube_t base, roof;
	vect_cube_t pillars;

	pool_deck_t(cube_t const &base_, cube_t const &roof_, unsigned mat_id_, bool dim_, bool dir_);
	void calc_pillars(cube_t const &ladder);
	bool has_roof() const {return !roof.is_all_zeros();}
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct beach_ball_t : public city_obj_t {
	vector3d orient;
	beach_ball_t(point const &pos_, float radius_, vector3d const &orient_);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct pool_float_t : public city_obj_t {
	colorRGBA color;
	pool_float_t(point const &pos_, float radius_, colorRGBA const &color_);
	float get_inner_radius() const {return 0.3*radius;}
	float get_outer_radius() const {return radius - get_inner_radius();}
	float get_height      () const {return 2.0*get_inner_radius();}
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

class power_pole_t : public city_obj_t {
	struct wire_t {
		point pts[2], pole_base; // pts: building/streetlight => power lines
		float rscale;
		wire_t(point const &p1, point const &p2, float rscale_=1.0) : pole_base(p1), rscale(rscale_) {pts[0] = p1; pts[1] = p2;}
	};
	bool at_grid_edge, at_line_end[2], residential;
	uint8_t dims; // bit mask for direction the wires run
	float pole_radius, bsphere_radius, wires_offset, pole_spacing[2];
	point base, center; // base of the pole and center of wires/bcube
	cube_t bcube_with_wires;
	vector<wire_t> wires; // in addition to the normal connector wires

	float get_wire_radius    () const {return 0.08*pole_radius;}
	float get_bar_extend     () const {return 8.00*pole_radius;} // distance from the center that the wooden bar holding the wires extends in each side in !dim
	float get_hwire_spacing  () const {return 0.75*get_bar_extend();}
	float get_vwire_spacing  () const {return 0.25*get_bar_extend();}
	float get_standoff_height() const {return 0.3*pole_radius;}
	bool has_dim_set(unsigned d) const {return (dims & (1<<d));}
	cube_t calc_cbar(bool d) const;
public:
	power_pole_t(point const &base_, point const &center_, float pole_radius_, float height, float wires_offset_,
		float const pole_spacing_[2], uint8_t dims_, bool at_grid_edge_, bool const at_line_end_[2], bool residential_);
	bool is_at_grid_edge () const {return at_grid_edge;}
	bool has_transformer () const {return (dims == 3);}
	float get_pole_radius() const {return pole_radius;}
	point const &get_base() const {return base;}
	point get_top() const {return point(base.x, base.y, bcube.z2());}
	void get_wires_conn_pts(point pts[3], bool d) const;
	void get_top_wires_conn_pts(point pts[3]) const {get_wires_conn_pts(pts, ((dims&1) ? 0 : 1));} // use X if enabled, otherwise Y
	float get_bsphere_radius(bool shadow_only) const {return (shadow_only ? radius : bsphere_radius);} // non-shadow pass includes wires bsphere radius
	cube_t const &get_outer_bcube() const {return bcube_with_wires;}
	cube_t get_bird_bcube  () const {return get_ped_occluder();} // centered on the pole; same as pedestrians
	cube_t get_ped_occluder() const;
	point get_nearest_connection_point(point const &to_pos, bool near_power_pole) const;
	void get_top_wire_end_pts(point top_wires[2][3][2]) const;
	point get_transformer_center() const;
	bool add_wire(point const &p1, point const &p2, bool add_pole, bool power_only);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct hcap_space_t : public oriented_city_obj_t { // handicap space
	unsigned pspace_ix;
	hcap_space_t(point const &pos_, float radius_, bool dim_, bool dir_, unsigned psix);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};
struct hcap_with_dist_t : public hcap_space_t {
	float dmin_sq;
	hcap_with_dist_t(hcap_space_t const &hs, cube_t const &plot, vect_cube_t &bcubes, unsigned bcubes_end);
	bool operator<(hcap_with_dist_t const &v) const {return (dmin_sq < v.dmin_sq);}
};

struct parking_space_t { // parking space; not drawn
	bool dim=0, dir=0, blocked=0, is_hcap=0;
	mutable bool has_active_car=0, occupied=0;
	int car_ix=-1; // index of dynamic car parked in this spot, if present
	unsigned p_lot_ix=0, row_ix=0, col_ix=0;
	point center;

	parking_space_t(point const &c, bool dim_, bool dir_, unsigned pix, unsigned rix, unsigned cix) :
		dim(dim_), dir(dir_), p_lot_ix(pix), row_ix(rix), col_ix(cix), center(c) {}
	bool is_avail() const {return !(occupied || blocked);}
	// these two shouldn't be const, but they're called from other const functions; car state is considered mutable because it's temporary
	void add_car   () const {assert(is_avail() && !has_active_car); occupied = has_active_car = 1;}
	void remove_car() const {assert(has_active_car); occupied = has_active_car = 0;}
};
typedef vector<parking_space_t> vect_parking_space_t;

struct manhole_t : public city_obj_t {
	manhole_t(point const &pos_, float radius_) : city_obj_t(pos_, radius_) {set_bcube_from_vcylin(pos, get_height(), radius);}
	float get_height() const {return 0.01*radius;}
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct street_sewer_t : public oriented_city_obj_t {
	street_sewer_t(cube_t const &c, bool dim_, bool dir_) : oriented_city_obj_t(c, dim_, dir_) {}
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct mailbox_t : public model_city_obj_t {
	mailbox_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	float get_height() const {return 2.0*radius;}
	virtual unsigned get_model_id() const {return OBJ_MODEL_MAILBOX;}
};

struct bicycle_t : public model_city_obj_t {
	bicycle_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_BICYCLE;}
};

struct swingset_t : public model_city_obj_t {
	float anim_time=0.0, anim_scale=0.0;

	swingset_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_SWINGSET;}
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	void next_frame(point const &camera_bs, float fticks_stable);
};

struct trampoline_t : public model_city_obj_t {
	trampoline_t(point const &pos_, float height, rand_gen_t &rgen);
	virtual unsigned get_model_id() const {return OBJ_MODEL_TRAMPOLINE;}
};

struct dumpster_t : public model_city_obj_t {
	dumpster_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_DUMPSTER;}
};

struct umbrella_t : public model_city_obj_t { // large beach umbrella
	umbrella_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id(), 1) {} // is_cylinder=1
	virtual unsigned get_model_id   () const {return OBJ_MODEL_BIG_UMBRELLA;}
	virtual float get_xy_coll_radius() const {return 0.33*model_city_obj_t::get_xy_coll_radius();} // smaller radius because we only collide with the vertical pole
};

struct potted_plant_t : public multi_model_city_obj_t {
	potted_plant_t(point const &pos_, float height, bool dim_, bool dir_, unsigned model_select) :
		multi_model_city_obj_t(pos_, height, dim_, dir_, OBJ_MODEL_PLANT, model_select, 1) {} // is_cylinder=1
};

struct flower_t : public multi_model_city_obj_t {
	flower_t(point const &pos_, float height, bool dim_, bool dir_, unsigned model_select) :
		multi_model_city_obj_t(pos_, height, dim_, dir_, OBJ_MODEL_FLOWER, model_select, 1) {min_alpha = 0.5;} // is_cylinder=1
};

struct picnic_t : public model_city_obj_t {
	picnic_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_PICNIC;}
};

struct bb_hoop_t : public model_city_obj_t {
	bb_hoop_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_BB_HOOP;}
};

struct mail_dropbox_t : public model_city_obj_t {
	mail_dropbox_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_MAIL_DROPBOX;}
};

struct car_battery_t : public model_city_obj_t {
	car_battery_t(point const &pos_, float height, bool dim_, bool dir_) : model_city_obj_t(pos_, height, dim_, dir_, get_model_id()) {}
	virtual unsigned get_model_id() const {return OBJ_MODEL_CAR_BAT;}
};

struct traffic_cone_t : public city_obj_t {
	traffic_cone_t(point const &pos_, float radius_);
	float get_height() const {return 2.0*radius;}
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct sculpture_t : public city_obj_t {
	int rseed;
	colorRGBA color;

	sculpture_t(cube_t const &bcube_, int rseed_);
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct bike_rack_t : public oriented_city_obj_t {
	unsigned num_slots=0;

	bike_rack_t(cube_t const &c, bool dim_, bool dir_);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	void get_bike_pos_vect(vector<point> &bposs, rand_gen_t &rgen) const;
};

class park_heightmap_t;

class pond_t : public city_obj_t {
	class cat_tail_draw_data_t {
		unsigned num_cap_verts=0, num_cap_ixs=0, num_leaf_verts=0, num_leaf_ixs=0;
		indexed_vao_manager_t cap_vao, leaf_vao;
	public:
		bool is_setup() const {return cap_vao.is_valid();}
		size_t get_gpu_mem() const {return (cap_vao.gpu_mem + leaf_vao.gpu_mem);}
		void create_verts(vect_cube_t const &cat_tails, unsigned rseed);
		void draw(draw_state_t &dstate, bool shadow_only) const;
	};
	unsigned rseed;
	vector<sphere_t> lily_pads;
	vect_cube_t cat_tails;
	mutable cat_tail_draw_data_t ctdd; // must be resettable from draw(), which is const
public:
	pond_t(point const &pos_, float x_radius, float y_radius, float depth, float water_z, unsigned rseed);
	bool  has_cat_tails () const {return !cat_tails.empty();}
	float get_water_zval() const {return bcube.z2();}
	size_t get_gpu_mem  () const {return ctdd.get_gpu_mem();}
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void gen_vegetation(park_heightmap_t const &hmap);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	void draw_lily_pads(draw_state_t &dstate, city_draw_qbds_t &qbds, bool shadow_only, float dist) const;
	void draw_cat_tails(draw_state_t &dstate, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	bool point_contains_xy(point const &p) const;
	bool update_depth_if_underwater(point const &p, float &depth) const;
};

struct ww_elevator_t;

struct walkway_t : public oriented_city_obj_t, public walkway_base_t {
	colorRGBA map_mode_color;
	cube_t elevator_cut;
	bool elevator_dir=0;

	walkway_t(bldg_walkway_t const &w);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	cube_t get_floor_occluder() const;
	void attach_elevator(ww_elevator_t const &e);
};

struct pillar_t : public city_obj_t { // for walkway support
	bool is_concrete;

	pillar_t(cube_t const &bcube_, bool is_concrete_) : city_obj_t(bcube_), is_concrete(is_concrete_) {}
	float get_cylin_radius() const {return 0.25*(bcube.dx() + bcube.dy());}
	bool draw_this_pass(unsigned pass_ix) const {return (is_concrete == (pass_ix == 0));}
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct ww_elevator_t : public oriented_city_obj_t { // elevator connected to overhead walkway
	bool player_was_inside=0;
	float floor_spacing, platform_zval, target_pzval, lo_door_open=0.0, hi_door_open=0.0, velocity_z=0.0;
	cube_t ww_bcube;
	static vect_cube_t doors; // reused across elevators and frames

	ww_elevator_t(cube_t const &c, bool dim_, bool dir_, float fs, cube_t const &ww_bcube_);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	float get_floor_thickness() const {return 0.5*FLOOR_THICK_VAL_WINDOWLESS*floor_spacing;} // half as thick as a building floor since we have top/bottom of shaft and platform
	float get_fc_thick       () const {return 0.50*get_floor_thickness();}
	float get_glass_thickness() const {return 0.75*get_floor_thickness();}
	float get_platform_height() const {return (floor_spacing - get_floor_thickness());} // same as building get_floor_ceil_gap()
	unsigned get_num_floors  () const {return round_fp((bcube.z2() - ww_bcube.z1())/floor_spacing);} // in walkway
	void get_glass_sides(cube_with_ix_t sides[4]) const;
	void get_door_cubes() const;
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	bool point_on_platform(point const &camera_bs, float exp=0.0) const;
	void next_frame(point const &camera_bs, float fticks_stable);
};

struct ug_elevator_t : public oriented_city_obj_t { // underground elevator to mall
	cube_t cubes[5]; // left, right, back, top, step

	ug_elevator_t(ug_elev_info_t const &uge);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct parking_solar_t : public oriented_city_obj_t {
	unsigned num_spaces, num_rows;
	parking_solar_t(cube_t const &c, bool dim_, bool dir_, unsigned ns, unsigned nr);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	vect_cube_t const &get_legs() const;
};

struct obj_with_roof_pavement_lights_t : public oriented_city_obj_t {
	bool has_daytime_lights=0;
	mutable unsigned lights_enabled=0; // bit mask per light; mutable so that cars can change light state in their update logic
	cube_t roof, pavement;

	obj_with_roof_pavement_lights_t(cube_t const &bcube_, bool dim_, bool dir_) : oriented_city_obj_t(bcube_, dim_, dir_) {}
	void enable_light (unsigned lane_ix) const {lights_enabled |=  (1 << lane_ix);} // must be const
	void disable_light(unsigned lane_ix) const {lights_enabled &= ~(1 << lane_ix);} // must be const
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw_road_pavement(draw_state_t &dstate, city_draw_qbds_t &qbds) const;
	void draw_lights(draw_state_t &dstate, city_draw_qbds_t &qbds, cube_t const *lights, unsigned num_lights) const;
	void add_lights(vector3d const &xlate, cube_t &lights_bcube, float ldist, cube_t const *lights,
		bool *cached_smaps, cube_t const *clip_cubes, unsigned num_lights, bool car_is_using) const;
	bool proc_roof_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};
struct reservable_t { // shared with gas stations and car wash/service station buildings
	static unsigned const num_lanes=4;
	bool ent_dir;
	unsigned plot_ix, obj_ix;
	mutable bool lane_reserved[num_lanes]={}, out_reserved=0; // for car logic

	reservable_t(bool edir, unsigned pix, unsigned oix) : ent_dir(edir), plot_ix(pix), obj_ix(oix) {}
	int get_avail_lane(rand_gen_t &rgen, int skip_lane_ix=-1) const;
	void reserve_lane(unsigned lane_ix) const;
	bool reserve_output_lane(unsigned cur_lane_ix) const;
	void leave_output_lane() const;
};
struct gs_reservation_t {
	bool valid=0;
	unsigned gs_ix=0, lane_ix=0;
	point entrance_pos;

	gs_reservation_t() {}
	gs_reservation_t(unsigned gix, unsigned lix, point const &epos) : valid(1), gs_ix(gix), lane_ix(lix), entrance_pos(epos) {}
};

struct gas_pump_t : public multi_model_city_obj_t {
	gas_pump_t(point const &pos_, float height, bool dim_, bool dir_, unsigned model_sel) : multi_model_city_obj_t(pos_, height, dim_, dir_, OBJ_MODEL_GAS_PUMP, model_sel) {}
};
struct gas_station_t : public obj_with_roof_pavement_lights_t, public reservable_t {
	static unsigned const num_pillars=4, num_lights=5;
	cube_t pillars[num_pillars], lights[num_lights];
	mutable bool cached_smaps[num_lights]={}; // for lights
	vector<gas_pump_t> pumps;
	vector<manhole_t > manholes;

	gas_station_t(cube_t const &c, bool dim_, bool dir_, bool edir, unsigned pix, unsigned gix, unsigned rand_val);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	bool line_intersect(point const &p1, point const &p2, float &t) const;
	void add_ped_colliders(vect_cube_t &colliders) const;
	void add_lights(vector3d const &xlate, cube_t &lights_bcube, bool night_mode) const;
	// car lane management logic
	driveway_t get_entrance_for_lane(unsigned lane_ix) const;
	driveway_t get_exit_lane() const;
	driveway_t get_driveway_for_lane(unsigned lane_ix) const;
	int get_avail_lane(point &entrance_pos, rand_gen_t &rgen) const;
};

enum {CITY_BLDG_CARWASH=0, CITY_BLDG_SERVICE, NUM_CITY_BLDG_TYPES};
string const city_btype_names[NUM_CITY_BLDG_TYPES] = {"Car Wash", "Service"};

struct city_bldg_t : public obj_with_roof_pavement_lights_t, public reservable_t {
	uint8_t btype=0;
	bool has_back_wall=0, sloped_roof=0;
	cube_t bldg, exit_driveway, bcube_with_extras, bays[num_lanes], lights[num_lanes], light_clip_cubes[num_lanes];
	mutable bool cached_smaps[num_lanes]={}; // for lights
	mutable unsigned lane_in_use=0; // bit flags for for car washes
	vect_cube_t walls, tires, tire_stacks;
	vect_cube_with_ix_t barrels; // ix stores material

	city_bldg_t(cube_t const &c, bool dim_, bool dir_, bool edir, unsigned pix, unsigned bix, uint8_t btype_, rand_gen_t &rgen);
	bool has_exit() const {return !exit_driveway.is_all_zeros();}
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	void add_lights(vector3d const &xlate, cube_t &lights_bcube, bool night_mode) const;
	void add_car_batteries(vector<car_battery_t> &batteries, rand_gen_t &rgen) const;
	// car lane management logic
	driveway_t get_entrance_for_lane(unsigned lane_ix) const;
	driveway_t get_exit_lane() const;
	driveway_t get_driveway_for_lane(unsigned lane_ix, bool car_dim, bool car_in_driveway) const;
	int get_avail_lane(point &entrance_pos, rand_gen_t &rgen) const;
	void register_car(car_t const &car) const;
};

struct wind_turbine_t : public model_city_obj_t {
	float rot_rate=0.0, rot_angle=0.0, base_radius=0.0;

	wind_turbine_t(cube_t const &c, bool dim_, bool dir_, float rr) : model_city_obj_t(c, dim_, dir_), rot_rate(rr), base_radius(0.25*radius) {}
	void next_frame(vector3d const &xlate);
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	void draw(road_draw_state_t &dstate, float fog_dist, bool shadow_only) const;
	virtual unsigned get_model_id() const {return OBJ_MODEL_WIND_TUR;}
};

struct city_bird_base_t : public city_obj_t {
	vector3d dir;
	city_bird_base_t(point const &pos_, float height, vector3d const &dir, unsigned model_id);
};

struct pigeon_t : public city_bird_base_t {
	pigeon_t(point const &pos_, float height, vector3d const &dir_) : city_bird_base_t(pos_, height, dir_, OBJ_MODEL_PIGEON) {}
	static void pre_draw (draw_state_t &dstate, bool shadow_only) {disable_hemi_lighting_pre_post(dstate, shadow_only, 0);}
	static void post_draw(draw_state_t &dstate, bool shadow_only) {disable_hemi_lighting_pre_post(dstate, shadow_only, 1);}
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

class city_obj_placer_t;
float const BIRD_ZVAL_ADJ = -0.05;

class city_bird_t : public city_bird_base_t {
	bool hit_min_alt=0;
	uint8_t state=0;
	unsigned loc_ix=0;
	float height=0.0, anim_time=0.0, takeoff_time=0.0, start_end_zmax=0.0, next_poop_time=0.0;
	vector3d velocity, dest_dir;
	point dest, prev_frame_pos;
	colorRGBA color;

	bool is_close_to_player() const;
	bool is_anim_cycle_complete(float new_anim_time) const;
	bool in_landing_dist() const;
	unsigned get_model_anim_id() const {return state;}
	void set_takeoff_time(rand_gen_t &rgen);
	void adjust_new_dest_zval();
	bool check_for_mid_flight_coll(float dir_dp, city_obj_placer_t &placer, rand_gen_t &rgen);
public:
	city_bird_t(point const &pos_, float height_, vector3d const &init_dir, colorRGBA const &color_, unsigned loc_ix_, rand_gen_t &rgen);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	void next_frame(float timestep, float delta_dir, point const &camera_bs, bool &tile_changed, bool &bird_moved, city_obj_placer_t &placer, rand_gen_t &rgen);
	bool dest_valid() const {return (dest != zero_vector);}
};

struct sign_t : public oriented_city_obj_t {
	bool two_sided, emissive, small, scrolling, free_standing, in_skyway;
	int sign_id=-1; // >= 0 means this is one of multiple alternatives
	float draw_zmin=0.0; // for skyway signs
	float frame_width=0.0; // relative to height
	float char_space=0.0; // for scrolling text
	colorRGBA bkg_color, text_color, frame_color;
	cube_t connector, frame_bcube, text_bcube;
	string text;
	vector<float> char_pos; // used for scrolling while drawing

	sign_t(cube_t const &bcube_, bool dim_, bool dir_, string const &text_, colorRGBA const &bc, colorRGBA const &tc,
		bool two_sided_=0, bool emissive_=0, bool small_=0, bool scrolling_=0, bool fs=0, bool in_skyway_=0, cube_t const &conn=cube_t());
	bool is_hospital_sign() const {return (text == "Hospital");}
	void set_frame(float fwidth, colorRGBA const &fcolor);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	void draw_text(draw_state_t &dstate, city_draw_qbds_t &qbds, string const &text_to_draw, float first_char_clip_val=0.0, float last_char_clip_val=0.0, float advance_val=0.0) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct stopsign_t : public oriented_city_obj_t {
	unsigned num_way;

	stopsign_t(point const &pos_, float height, float width, bool dim_, bool dir_, unsigned num_way_);
	cube_t get_bird_bcube() const;
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct city_flag_t : public oriented_city_obj_t {
	cube_t flag_bcube;
	point pole_base;
	float pole_radius;
	int flag_id; // -1 is default
	bool draw_as_model;

	city_flag_t(cube_t const &flag_bcube_, bool dim_, bool dir_, point const &pole_base_, float pradius, int flag_id_=-1);
	bool is_horizontal() const {return (flag_bcube.dz() > flag_bcube.get_sz_dim(!dim));}
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only) {disable_hemi_lighting_pre_post(dstate, shadow_only, 1);}
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
};

struct newsrack_t : public oriented_city_obj_t {
	colorRGBA color;
	unsigned style=0;

	newsrack_t(point const &pos_, float height, float width, float depth, bool dim_, bool dir_, unsigned style_, colorRGBA const &color_);
	cube_t get_bird_bcube() const;
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct park_water_fountain_t : public oriented_city_obj_t {
	colorRGBA color;
	float cradius;
	unsigned variant;
	bool add_base;

	park_water_fountain_t(point const &pos_, float height, float cradius_, bool dim_, bool dir_, unsigned var, colorRGBA const &color_, bool add_base_);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	bool add_dog_water() const {return (variant & 1);}
	float get_overlay_radius() const {return cradius;} // for overhead map mode
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
};

struct parking_gate_t : public oriented_city_obj_t {
	bool is_open;
	cube_t body, arm;

	parking_gate_t(cube_t const &c, bool dim_, bool dir_, bool is_open_);
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	cube_t get_bird_bcube() const {return (is_open ? arm : body);} // land on arm if open, otherwise body
};

struct clothesline_t : public oriented_city_obj_t {
	struct item_t : public cube_t { // clothing item
		unsigned id;
		bool is_model, dir;
		colorRGBA color;
		item_t(cube_t const &bc, unsigned id_, bool m, bool d, colorRGBA const &c) : cube_t(bc), id(id_), is_model(m), dir(d), color(c) {}
	};
	float height, lradius, pradius; // clothes height, line radius, pole radius
	point ends[2];
	vector<item_t> clothes;

	clothesline_t(point const &p1, point const &p2, float height_, rand_gen_t rgen);
	static void pre_draw (draw_state_t &dstate, bool shadow_only);
	static void post_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
private:
	bool add_item(unsigned id, float dz, float hwidth, float hthick, float zadj, bool is_model, bool cdir, colorRGBA const &color, rand_gen_t &rgen);
};

struct falling_leaf_t {
	unsigned tree_type;
	float lsize, xy_angle, tilt_angle, rot_rate, vel_z=0.0;
	point pos;
	vector3d tilt_axis;
	colorRGBA color;

	falling_leaf_t(point const &pos_, float sz, colorRGBA const &c, unsigned ttype, rand_gen_t &rgen);
	void draw(draw_state_t &dstate, int &prev_ttype) const;
	void apply_physics(float timestep);
};

struct park_path_t : public city_obj_t {
	vector<point> pts;
	float hwidth;
	colorRGBA color;
	cube_t plot;
	bool dim, is_creek; // else sidewalk
	bool has_creek_crossing=0; // for sidewalks

	park_path_t(float hwidth_, colorRGBA const &color_, cube_t const &plot_, bool dim_, bool is_creek_) :
		hwidth(hwidth_), color(color_), plot(plot_), dim(dim_), is_creek(is_creek_) {}
	void calc_bcube_bsphere();
	static void pre_draw(draw_state_t &dstate, bool shadow_only);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, float dist_scale, bool shadow_only) const;
	bool check_cube_coll_xy(cube_t const &c) const;
	bool check_cylin_overlaps_xy(point const &p, float sphere_radius) const;
	bool check_point_contains_xy(point const &p) const {return check_cylin_overlaps_xy(p, 0.0);}
	bool line_intersect_center_xy(point const &lp1, point const &lp2, point &p_int) const;
};

struct park_rock_t {
	point pos;
	vector3d radius, dir;
	float angle=0.0;
	colorRGBA color;
};

// for storing park heightmaps that contains lower areas for ponds and creeks and drawing park objects
class park_heightmap_t {
	unsigned nx=0, ny=0, nverts=0, nindices=0;
	float z_ground, z_water;
	cube_t bcube, hill_bc, pond_bc; // at the moment we can only have a single hill per park
	vector<cylinder_3dw> creek_crossings; // used for drawing pipes
	vector<park_rock_t> rocks;
	vector<float> heights;
	indexed_vao_manager_t vao_mgr;

	void xy_from_pt(point const &p, unsigned &x, unsigned &y) const;
	void xy_range_from_cube(cube_t const &c, unsigned &x1, unsigned &y1, unsigned &x2, unsigned &y2) const;
	point pt_from_xy(unsigned x, unsigned y) const;
	void lower_height(unsigned x, unsigned y, float zval);
	void raise_height(unsigned x, unsigned y, float zval);
	void add_creek_rocks(park_path_t const &creek, rand_gen_t &rgen);
public:
	park_heightmap_t(cube_t const &c, unsigned nx_, unsigned ny_, pond_t const *const pond, vector<park_path_t> const &ppaths,
		unsigned ppath_start, vector<cylinder_3dw> const &ccs, rand_gen_t &rgen);
	cube_t const &get_hill() const {return hill_bc;}
	size_t get_gpu_mem() const {return vao_mgr.gpu_mem;}
	void create_verts();
	void draw(draw_state_t &dstate, bool draw_terrain, bool draw_water);
	float get_zval_at_pos(point const &pos_bs) const;
	bool set_pos_zval(point &pos, float radius, point const &xlate, vector<park_path_t> const &ppaths) const;
};

class tile_drawer_t;

struct moving_walkway_t : public cube_t {
	bool dim, dir, active=1;
	float speed; // sped is always positive; dir is movement dir
	mutable int last_update_frame=0;
	mutable float move_time=0.0;
	cube_t track, sides[2];

	moving_walkway_t(cube_t const &c, bool dim_, bool dir_, float speed_=0.0);
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, tile_drawer_t &td, bool shadow_only, bool reflection_pass, bool draw_track, bool draw_sides) const;
	bool proc_sphere_coll(point &pos, point const &p_last, float radius, point const &xlate, vector3d *cnorm) const;
};

struct skyway_t : public city_obj_t {
	struct roof_light_t : public point {
		mutable bool cached_smap=0;
		roof_light_t(point const &p) : point(p) {}
	};
	bool valid=0, dim=0; // but no dir
	unsigned num_roof_panels=1;
	float window_z1=0.0;
	cube_t bot, top;
	vector<skyway_conn_t> ww_conns; // connection points to building walkways; ix envodes 2*dim + dir
	vect_cube_t entrances, sides, steps;
	vector<moving_walkway_t> mwws;
	vector<roof_light_t> lights;

	skyway_t() {}
	void init(cube_t const &c, bool dim_);
	// Note: no pre_draw() and post_draw() because there can be only one
	void draw(draw_state_t &dstate, city_draw_qbds_t &qbds, bool shadow_only, bool reflection_pass) const;
	void draw_glass_surfaces(draw_state_t &dstate, city_draw_qbds_t &qbds) const;
	bool proc_sphere_coll(point &pos_, point const &p_last, float radius_, point const &xlate, vector3d *cnorm) const;
	cube_t get_floor_occluder() const;
	void get_building_signs(vector<sign_t> &signs) const;
	bool are_lights_on() const;
	void add_lights(vector3d const &xlate, cube_t &lights_bcube) const;
};

struct bird_place_t {
	point pos;
	vector3d orient;
	bool on_ground=0, in_use=0, use_orient=0;

	bird_place_t(point const &pos_, rand_gen_t &rgen) : pos(pos_), on_ground(1), use_orient(0) {set_rand_orient(rgen);} // ground constructor
	bird_place_t(point const &pos_, bool dim, bool dir, bool use_orient_=1) : pos(pos_), orient(vector_from_dim_dir(dim, dir)), on_ground(0), use_orient(use_orient_) {}
	void set_rand_orient(rand_gen_t &rgen) {orient = rgen.signed_rand_vector_spherical();}
};
struct vect_bird_place_t : public vector<bird_place_t> {
	void add_placement(cube_t const &obj, bool dim, bool dir, bool orient_dir, float spacing, rand_gen_t &rgen);
	void add_placement_centerline(cube_t const &obj, bool dim, bool dir, rand_gen_t &rgen);
	void add_placement_rand_dim_dir(cube_t const &obj, float spacing, rand_gen_t &rgen);
	void add_placement_top_center(cube_t const &obj, rand_gen_t &rgen);
};

class bird_poop_manager_t {
	struct poop_t : public sphere_t {
		vector3d vel;
		poop_t(point const &pos_, float radius_, vector3d const &init_vel) : sphere_t(pos_, radius_), vel(init_vel) {}
	};
	struct splat_t : public sphere_t {
		float time;
		vector3d dir;
		splat_t(point const &pos_, float radius_, vector3d const &dir_) : sphere_t(pos_, radius_), time(tfticks), dir(dir_) {}	
		void add_quad(quad_batch_draw &qbd) const {qbd.add_quad_dirs(pos, radius*dir, radius*cross_product(dir, plus_z), WHITE, plus_z);}
	};
	vector<poop_t > poops;
	vector<splat_t> splats;
	cube_t city_bounds;
	quad_batch_draw splat_qbd;
	rand_gen_t rgen;

	void remove_oldest_splat();
public:
	void init(cube_t const &city_bounds_) {city_bounds = city_bounds_;}
	void add(point const &pos, float radius, vector3d const &init_vel) {poops.emplace_back(pos, radius, init_vel);}
	void next_frame(float fticks_stable);
	void draw(shader_t &s, vector3d const &xlate);
};

class city_obj_groups_t : public vector<cube_with_ix_t> {
	map<uint64_t, vector<unsigned>> by_tile;
	cube_t bcube;
public:
	cube_t const &get_bcube() const {return bcube;}
	void clear();
	void insert_obj_ix(cube_t const &c, unsigned ix);
	template<typename T> void add_obj(T const &obj, vector<T> &objs);
	template<typename T> void create_groups (vector<T>       &objs, cube_t &all_objs_bcube);
	template<typename T> void update_obj_pos(vector<T> const &objs, cube_t &all_objs_bcube);

	template<typename T> void rebuild       (vector<T>       &objs, cube_t &all_objs_bcube) {
		clear();
		for (unsigned i = 0; i < objs.size(); ++i) {insert_obj_ix(objs[i].bcube, i);}
		create_groups(objs, all_objs_bcube);
	}
};

struct vect_cube_with_bbox_t : public vect_cube_t {
	cube_t bcube;
	void add(cube_t const &c);
};
class cubes_grid_t {
	static constexpr unsigned NDIV=8; // in each dim
	vect_cube_with_bbox_t cubes[NDIV][NDIV]; // {y, x}
	cube_t row_bcubes[NDIV];
public:
	void add(cube_t const &c, cube_t const &bcube);
	void finalize();
	bool has_overlap_xy(cube_t const &c, cube_t &blocker) const;
};

class city_obj_placer_t : private city_draw_qbds_t {
public: // road network needs access to parking lots and driveways for drawing
	vector<parking_lot_t> parking_lots;
	vector<driveway_t> driveways; // for houses
	float city_zval=0.0;
private:
	vector<bench_t> benches;
	vector<tree_planter_t> planters;
	vector<tree_dirt_t> tree_dirts;
	vector<trashcan_t> trashcans;
	vector<fire_hydrant_t> fhydrants;
	vector<substation_t> sstations;
	vector<fountain_t> fountains;
	vector<wfountain_t> wfounts;
	vector<statue_t> statues;
	vector<divider_t> dividers; // dividers for residential plots
	vector<swimming_pool_t> pools;
	vector<pool_ladder_t> pladders;
	vector<deck_chair_t> chairs;
	vector<pool_deck_t> pdecks;
	vector<power_pole_t> ppoles;
	vector<hcap_space_t> hcaps; // handicap signs painted on parking lots
	vector<manhole_t> manholes;
	vector<street_sewer_t> sewers;
	vector<mailbox_t> mboxes;
	vector<traffic_cone_t> tcones;
	vector<sculpture_t> sculptures;
	vector<pigeon_t> pigeons;
	vector<city_bird_t> birds;
	vector<sign_t> signs;
	vector<stopsign_t> stopsigns;
	vector<city_flag_t> flags;
	vector<newsrack_t> newsracks;
	vector<park_water_fountain_t> park_wfs;
	vector<parking_gate_t> pgates;
	vector<clothesline_t> clines;
	vector<park_path_t> ppaths;
	vector<swingset_t> swings;
	vector<trampoline_t> tramps;
	vector<umbrella_t> umbrellas;
	vector<bicycle_t> bikes;
	vector<dumpster_t> dumpsters;
	vector<potted_plant_t> plants;
	vector<flower_t> flowers;
	vector<picnic_t> picnics; // picnic tables
	vector<bb_hoop_t> bb_hoops;
	vector<pond_t> ponds;
	vector<walkway_t> walkways;
	vector<pillar_t> pillars;
	vector<ww_elevator_t> elevators;
	vector<ug_elevator_t> ug_elevs;
	vector<parking_solar_t> p_solars;
	vector<gas_station_t> gstations;
	vector<city_bldg_t> bldgs;
	vector<beach_ball_t> bballs;
	vector<pool_float_t> pfloats;
	vector<bike_rack_t> bike_racks;
	vector<mail_dropbox_t> dropboxes;
	vector<car_battery_t> car_bats;
	vector<falling_leaf_t> falling_leaves; // not used with groups
	// index is last obj in group
	city_obj_groups_t bench_groups, planter_groups, trashcan_groups, fhydrant_groups, sstation_groups, fountain_groups, wfount_groups, statue_groups, divider_groups,
		pool_groups, plad_groups, chair_groups, pdeck_groups, ppole_groups, hcap_groups, manhole_groups, mbox_groups, tcone_groups, pigeon_groups, bird_groups, sign_groups,
		stopsign_groups, flag_groups, nrack_groups, park_wf_groups, pgate_groups, cline_groups, ppath_groups, swing_groups, tramp_groups, umbrella_groups, bike_groups,
		dumpster_groups, plant_groups, flower_groups, picnic_groups, bb_hoop_groups, pond_groups, walkway_groups, pillar_groups, wwe_groups, uge_groups, p_solar_groups,
		gass_groups, bldg_groups, bball_groups, pfloat_groups, sewer_groups, sculpt_groups, brack_groups, tdirt_groups, dropbox_groups, car_bat_groups;
	skyway_t skyway; // optional
	vect_parking_space_t pspaces;
	vector<park_heightmap_t> park_hmaps;
	bird_poop_manager_t bird_poop_manager;
	vector<city_zone_t> sub_plots; // reused across calls
	cubes_grid_t grass_blockers;
	cube_t all_objs_bcube;
	vect_cube_t park_restrooms, park_grass_blockers;
	vect_bird_place_t bird_locs;
	rand_gen_t bird_rgen, leaf_rgen;
	unsigned num_spaces=0, filled_spaces=0, num_x_plots=0, num_y_plots=0;
	float plot_subdiv_sz=0.0;
	bool has_residential_plots=0;
	
	bool maybe_place_gas_station(road_plot_t const &plot, unsigned city_id, unsigned plot_ix, unsigned plot_id_offset,
		vect_cube_t const &plot_cuts, vector<car_t> &cars, vect_cube_t &bcubes, vect_cube_t &colliders, rand_gen_t rgen, bool add_cars);
	bool gen_parking_lots_for_plot(cube_t const &full_plot, vector<car_t> &cars, unsigned city_id, unsigned plot_ix,
		vect_cube_t &bcubes, vect_cube_t &colliders, vect_cube_t const &plot_cuts, rand_gen_t &rgen, bool add_cars);
	void add_cars_to_driveways(vector<car_t> &cars, vector<road_plot_t> const &plots, vector<vect_cube_t> &plot_colliders, unsigned city_id, rand_gen_t &rgen);
	void place_trees_in_plot(road_plot_t const &plot, vect_cube_t &blockers, vect_cube_t &colliders,
		vector<point> &tree_pos, vect_cube_t const &plot_cuts, rand_gen_t &rgen, unsigned buildings_end);
	void place_detail_objects(road_plot_t &plot, vect_cube_t &blockers, vect_cube_t &colliders, vector<point> &tree_pos, vect_cube_t const &pond_blockers,
		vect_cube_t const &plot_cuts, unsigned city_id, unsigned plot_ix, unsigned plot_id_offset, rand_gen_t &rgen, bool have_streetlights);
	void place_residential_plot_objects(road_plot_t const &plot, vect_cube_t &blockers, vect_cube_t &colliders, vector<road_t> const &roads,
		vect_cube_t const &pool_blockers, unsigned driveways_start, unsigned plot_ix, unsigned city_ix, unsigned plot_id_offset, cube_t &inner_space, rand_gen_t &rgen);
	bool place_swimming_pool(road_plot_t const &plot, city_zone_t const &yard, cube_with_ix_t const &house, bool dim, bool dir, bool shrink_dim,
		unsigned prev_blockers_end, unsigned plot_ix, unsigned city_ix, float divider_hwidth, float const translate_dist[2],
		vect_cube_t const &pool_blockers, vect_cube_t &blockers, vect_cube_t &colliders, rand_gen_t &rgen);
	bool check_bird_walkway_clearance(cube_t const &bc) const;
	void place_birds(cube_t const &city_bcube, rand_gen_t &rgen);
	void add_building_driveways(road_plot_t const &plot, vect_cube_t &temp_cubes, rand_gen_t &rgen, unsigned plot_ix);
	void place_stopsigns_in_isec(road_isec_t &isec);
	void place_objects_in_isec(road_isec_t &isec, bool is_residential, vector<point> const &hospital_signs, rand_gen_t &rgen);
	void add_ssign_and_slight_plot_colliders(vector<road_plot_t> const &plots, vector<road_isec_t> const isecs[3], vector<vect_cube_t> &plot_colliders) const;
	void add_objs_on_buildings(road_plot_t const &plot, vect_cube_t &blockers, vect_cube_t &colliders, vector<point> &hospital_signs);
	template<typename T> void draw_objects(vector<T> const &objs, city_obj_groups_t const &groups, draw_state_t &dstate, float dist_scale,
		bool shadow_only, bool has_immediate_draw=0, bool draw_qbd_as_quads=0, float specular=0.75, float shininess=50.0, float metalness=0.0);
	bool connect_power_to_point(point const &at_pos, bool near_power_pole, bool power_only);
	void connect_power_to_buildings(vector<road_plot_t> const &plots);
	bool check_walkway_coll_xy(point const &pos, float radius) const;
	void next_frame_birds(point const &camera_bs, float fticks_stable);
public:
	bool has_plot_dividers() const {return !dividers.empty();}
	bool have_animations  () const {return !birds   .empty();} // only birds are animated
	bool has_residential  () const {return has_residential_plots;}
	bool has_gas_station  () const {return !gstations.empty();}
	size_t get_gpu_mem() const;
	vector<power_pole_t> const &get_power_poles() const {return ppoles;} // used for city connectivity
	void set_plot_subdiv_sz(float sz) {plot_subdiv_sz = sz;}
	void gen_parking_and_place_objects(vector<road_plot_t> &plots, vector<vect_cube_t> &plot_colliders, vector<car_t> &cars,
		vector<road_t> const &roads, vector<road_isec_t> isecs[3], cube_t const &city_bcube, vect_cube_t const &plot_cuts,
		unsigned city_id, unsigned plot_id_offset, bool have_cars, bool is_residential, bool have_streetlights);
	void remap_parking_lot_ixs();
	int select_dest_parking_space(unsigned driveway_ix, bool allow_hcap, bool reserve_spot, float car_len, rand_gen_t &rgen) const;
	point get_parking_space_center(unsigned pspace_ix) const {assert(pspace_ix < pspaces.size()); return pspaces[pspace_ix].center;}
	parking_lot_t const &get_parking_lot(unsigned ix) const {assert(ix < parking_lots.size()); return parking_lots[ix];}
	bool add_skyway(cube_t const &city_bcube, vect_bldg_walkway_t const &walkway_cands, rand_gen_t rgen);
	void bind_elevators_to_building_walkways(cube_t const &city_bcube) const;
	void finalize_streetlights_power_grass_blockers(streetlights_t &sl, vector<vect_cube_t> &plot_colliders);
	void add_manhole(point const &pos, float radius, bool is_over_road);
	void add_city_ug_elevator_entrances(vect_ug_elev_info_t const &uges);
	static bool subdivide_plot_for_residential(cube_t const &plot, vector<road_t> const &roads, float plot_subdiv_sz,
		unsigned parent_plot_ix, unsigned city_ix, vect_city_zone_t &sub_plots, cube_t &inner_space);
	void draw_detail_objects(draw_state_t &dstate, int shadow_only, bool reflection_pass);
	void draw_transparent_objects(draw_state_t &dstate);
	void add_lights(vector3d const &xlate, cube_t &lights_bcube) const;
	bool proc_sphere_coll(point &pos, point const &p_last, vector3d const &xlate, float radius, vector3d *cnorm, bool for_player) const;
	bool line_intersect(point const &p1, point const &p2, float &t) const;
	bool intersects_parking_lot  (cube_t const &c) const;
	bool intersects_city_building(cube_t const &c) const;
	bool player_under_roof(point const &camera_bs) const;
	bool get_color_at_xy(point const &pos, vect_cube_t const &plot_cuts, colorRGBA &color, bool skip_in_road) const;
	bool get_color_at_xy_pre_road(point const &pos, colorRGBA &color) const;
	void get_occluders(pos_dir_up const &pdu, vector3d const &xlate, vect_cube_t &occluders) const;
	void get_plot_cuts(cube_t const &plot, vect_cube_t &cuts) const;
	void get_paths_and_creeks(cube_t const &region, vector<park_path_t const *> &paths) const;
	bool cube_int_underground_obj(cube_t const &c) const;
	bool point_in_pond_xy(point const &pos) const;
	void get_ponds_in_xy_range(cube_t const &range, vect_cube_t &pond_bcs, bool for_plants) const;
	bool grass_blocked_for_park(point const &pos, float radius, cube_t const &pbb, cube_t &blocker) const;
	bool grass_blocked_for_plot(cube_t const &pbb, cube_t &blocker) const {return grass_blockers.has_overlap_xy(pbb, blocker);}
	// gas station and car wash logic
	gs_reservation_t reserve_nearest_gas_station_lane(point const &pos, rand_gen_t &rgen, float max_dist=0.0) const;
	driveway_t get_gas_station_driveway(car_t const &car) const;
	bool reserve_gas_station_exit_lane(car_t const &car) const;
	void leave_gas_station(unsigned gsix) const;
	void register_car_state(car_t const &car) const;
	gs_reservation_t reserve_nearest_car_wash_lane(point const &pos, rand_gen_t &rgen, float max_dist=0.0) const;
	driveway_t get_car_wash_driveway(car_t const &car, bool car_in_driveway=0) const;
	bool reserve_car_wash_exit_lane(car_t const &car) const;
	void leave_car_wash(unsigned bix) const;

	bool update_depth_if_underwater(point const &pos, float &depth) const;
	bool move_to_not_intersect_driveway(point &pos, float radius, bool dim) const;
	void next_frame();
	void play_sounds();
	// birds
	int check_path_segment_coll(point const &p1, point const &p2, float radius) const;
	bool choose_bird_dest(point const &pos, float radius, unsigned &loc_ix, point &dest_pos, vector3d &dest_dir);
	void add_bird_poop(point const &pos, float radius, vector3d const &init_vel);
}; // city_obj_placer_t

float get_power_pole_offset();
bool check_city_building_line_coll_bs_any(point const &p1, point const &p2);

