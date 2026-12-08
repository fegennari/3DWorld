// 3D World - Building/Company Names Signs, Flags, and Store Logo Textures
// by Frank Gennari 01/11/23

#include "function_registry.h"
#include "buildings.h"
#include "city_objects.h" // for sign_t

using std::string;

// names

bool is_shirt_model     (room_object_t const &obj);
bool is_long_shirt_model(room_object_t const &obj);
string gen_random_full_name(rand_gen_t &rgen); // from pedestrians.cpp
string choose_store_name(unsigned store_type, unsigned item_category, rand_gen_t &rgen);

string choose_family_name(rand_gen_t rgen) { // Note: deep copying so as not to update the state of the rgen that was passed in
	return gen_random_name(rgen); // use a generic random name to start with
}

namespace pixel_city {
// borrowed from Pixel City, by Shamus Young
// https://github.com/skeeto/pixelcity/blob/master/Texture.cpp
	static string const prefix[] = {"i", "Green ", "Mega", "Super ", "Omni", "e", "Hyper", "Global ", "Vital", "Next ", "Pacific ", "Metro", "Unity ", "G-",
							        "Trans", "Infinity ", "Superior ", "Monolith ", "Best ", "Atlantic ", "First ", "Union ", "National "};

	static string const name[] = {"Biotic", "Info", "Data", "Solar", "Aerospace", "Motors", "Nano", "Online", "Circuits", "Energy", "Med", "Robotic", "Exports", "Security",
		                          "Systems", "Financial", "Industrial", "Media", "Materials", "Foods", "Networks", "Shipping", "Tools", "Medical", "Publishing", "Enterprises",
		                          "Audio", "Health", "Bank", "Imports", "Apparel", "Petroleum", "Studios"};

	static string const suffix[] = {"Corp", " Inc.", "Co", "World", ".Com", " USA", " Ltd.", "Net", " Tech", " Labs", " Mfg.", " UK", " Unlimited", " One", " LLC"};

	string gen_company_name(rand_gen_t rgen) {
		string const cname(name[rgen.rand() % (sizeof(name) / sizeof(string))]);
		// randomly use a prefix OR suffix, but not both. Too verbose.
		if (rgen.rand_bool()) {return prefix[rgen.rand() % (sizeof(prefix) / sizeof(string))] + cname;}
		else                  {return cname + suffix[rgen.rand() % (sizeof(suffix) / sizeof(string))];}
	}
}

// similar to book_title_gen_t in draw_text.cpp
class store_name_gen_t {
	map<string, vector<string>> cat_map; // category => list of names
	bool loaded=0;

	void load_from_file(string const &fn) {
		std::ifstream in(fn.c_str());
		if (!in.good()) return;
		string line, cur_cat("general");

		while (std::getline(in, line)) {
			if (line.empty()) {} // skip empty lines
			else if (line.front() == '#') {} // skip comments
			else if (line.back () == ':') { // category
				line.pop_back();
				cur_cat = line;
			}
			else {cat_map[cur_cat].push_back(line);} // name
		} // end while()
		loaded = 1;
	}
	string choose_category(string const &cat_name, rand_gen_t &rgen) const {
		auto i(cat_map.find(cat_name));
		if (i == cat_map.end()) return ""; // category not found
		assert(!i->second.empty());
		return i->second[rgen.rand() % i->second.size()];
	}
	void ensure_loaded() {
		if (!loaded) {load_from_file("text_data/store_names.txt");} // should this come from a config file?
	}
public:
	string gen_name(unsigned store_type, unsigned item_category, rand_gen_t &rgen) {
		ensure_loaded();
		if (rgen.rand_float() < 0.1) {return gen_random_name(rgen, 5);} // 10% purely random generated name

		if (store_type == STORE_RETAIL && rgen.rand_float() < 0.5) { // query shelfrack type
			assert(item_category < NUM_RETAIL_CAT);
			string const name(choose_category(srack_categories[item_category], rgen)); // "boxed items", "food", "household goods", "kitchen", "electronics"
			if (!name.empty()) return name;
		}
		if (rgen.rand_float() < 0.75) { // query store type
			assert(store_type < NUM_STORE_TYPES);
			string const name(choose_category(store_type_strs[store_type], rgen)); // "clothing", "food", "book", "retail", "furniture"
			if (!name.empty()) return name;
		}
		string const name(choose_category("general", rgen)); // general store category
		if (!name.empty()) return name;
		return gen_random_name(rgen, 5); // fallback case
	}
	string gen_restaurant_name(rand_gen_t &rgen) {
		ensure_loaded();
		string const name(choose_category("restaurant", rgen));
		if (!name.empty()) return name;
		return gen_name(STORE_FOOD, RETAIL_FOOD, rgen); // fall back to food store if there are no restaurants
	}
};
store_name_gen_t store_name_gen;

string choose_store_name(unsigned store_type, unsigned item_category, rand_gen_t &rgen) { // for malls and possibly restaurants
	return store_name_gen.gen_name(store_type, item_category, rgen);
}

string choose_business_name(rand_gen_t rgen, building_type_t btype) {
	assert(btype < NUM_BUILDING_TYPES);
	if (btype == BTYPE_PARKING   ) {return "Parking" ;} // for now, parking structures only have "Parking" signs
	if (btype == BTYPE_RESTROOM  ) {return "Restroom";} // or no name/sign?
	if (btype == BTYPE_RESTAURANT) {return store_name_gen.gen_restaurant_name(rgen);}
	if (btype == BTYPE_DATACENTER && rgen.rand_float() < 0.1) {return "Skynet";} // 10% chance
	if (btype >= BTYPE_APARTMENT ) {return gen_random_name(rgen, 4) + " " + btype_names[btype];} // specialized building type
	if (rgen.rand_bool())          {return pixel_city::gen_company_name(rgen);}
	int const v(rgen.rand()%10);

	if (v == 0) { // 3 letter acronym
		string name;
		for (unsigned n = 0; n < 3; ++n) {name.push_back('A' + rand()%26);}
		return name;
	}
	string const base(gen_random_name(rgen, 4));
	switch (v) { // select a random suffix format
	case 1: return base;
	case 2: return base + (rgen.rand_bool() ? " Co" : " Company");
	case 3: return base + " Inc";
	case 4: return base + (rgen.rand_bool() ? " Ltd" : " Corp");
	case 5: return base + " & " + gen_random_name(rgen);
	case 6: return base + ", " + gen_random_name(rgen) + ", & " + gen_random_name(rgen);
	case 7: return (rgen.rand_bool() ? (rgen.rand_bool() ? "National " : "Global ") : (rgen.rand_bool() ? "United " : "American ")) + base;
	case 8: return base + (rgen.rand_bool() ? (rgen.rand_bool() ? " Bank" : " Trust") : (rgen.rand_bool() ? " Holdings" : " Industries")); // tower, if tall?
	case 9: return base + " " + gen_random_name(rgen);
	default: assert(0);
	}
	return ""; // never gets here
}

string store_info_t::get_full_name() const {
	string str;
	if (store_type == STORE_RETAIL) {assert(item_category < NUM_RETAIL_CAT); str += srack_categories[item_category] + "\n";}
	assert(store_type < NUM_STORE_TYPES);
	str += store_type_strs[store_type] + " store \n" + name;
	return str;
}

void building_t::assign_name(rand_gen_t &rgen) {
	name = (is_house ? choose_family_name(rgen) : choose_business_name(rgen, btype));
}
string building_t::get_name_for_floor(unsigned floor_ix) const {
	if (!multi_family) return name;
	// floor_ix includes basement; adjust to be relative to ground floor
	int const floor_ix_from_ground(floor_ix - get_floor_for_zval(ground_floor_z1 + 0.5*get_window_vspace()));
	if (floor_ix_from_ground <= 0) return name;
	rand_gen_t rgen;
	rgen.set_state(hash<string>{}(name), floor_ix_from_ground); // seed with hash of original name to create a new family name for an upper floor
	return choose_family_name(rgen);
}

string building_t::get_room_name(point const &pos, int room_id, unsigned floor_ix) const {
	if (room_id < 0) {room_id = get_room_containing_camera(pos);} // find room if not passed in; assumes pos is the camera/player
	if (room_id < 0) return ""; // no room
	int const store_id(interior->get_store_id_for_room(room_id));
	if (store_id >= 0) {return interior->mall_info->stores[store_id].get_full_name();} // store
	room_t const &room(get_room(room_id));
	unsigned room_type(room.get_room_type(floor_ix));
	if (interior->elevator_equip_room.contains_pt(pos)) {room_type = RTYPE_ELEV_EQUIP;} // inside the parking garage
	assert(room_type < NUM_RTYPES);
	return room_names[room_type];// + (room.has_stairs_on_floor(floor_ix) ? " (Stairs)" : "");
}

// signs

string const police_sign_str("Police"); // no name
string const &building_t::get_sign_text() const {return (is_police_stat() ? police_sign_str : name);}

void gen_text_verts(vector<vert_tc_t> &verts, point const &pos, string const &text, float tsize,
	vector3d const &column_dir, vector3d const &line_dir, bool use_quads=0, bool include_space_chars=0);

class sign_helper_t {
	map<string, unsigned> txt_to_id;
	vector<string> text;
public:
	unsigned register_text(string const &t) {
		auto it(txt_to_id.find(t));
		if (it != txt_to_id.end()) return it->second; // found
		unsigned const id(text.size());
		txt_to_id[t] = id; // new text, insert it
		text.push_back(t);
		assert(text.size() == txt_to_id.size());
		return id;
	}
	string const &get_text(unsigned id) const {
		assert(id < text.size());
		return text[id];
	}
};

sign_helper_t sign_helper;

colorRGBA choose_sign_color(rand_gen_t &rgen, bool emissive=0) {
	// regular sign text colors must be dark for good contrast with the white background; emissive colors must be bright to contrast with the dark sky and buildings
	colorRGBA const sign_green(0.0, 0.7, 0.0), sign_blue(0.05, 0.05, 1.0); // adjust brightness for emissive sign colors
	colorRGBA const sign_colors    [8] = {DK_RED, DK_BLUE, DK_BLUE, DK_BROWN, BLACK, BLACK, BLACK, BLACK};
	colorRGBA const emissive_colors[5] = {RED, sign_green, sign_blue, RED, sign_blue};
	return (emissive ? emissive_colors[rgen.rand() % 5] : sign_colors[rgen.rand() % 8]);
}

unsigned register_sign_text(string        const &text) {return sign_helper.register_text(text);}
string const &get_sign_text(room_object_t const &obj ) {return sign_helper.get_text(obj.obj_id);}

// here dim and dir are the direction the text is read
float clip_char_quad(vector<vert_tc_t> &verts, unsigned start_ix, bool dim, bool dir, float lo_val, float hi_val) {
	assert(start_ix + 4 <= verts.size());
	cube_t range(verts[start_ix].v); // only X and Y are used
	float tc_lo(verts[start_ix].t[0]), tc_hi(tc_lo);
	
	for (unsigned n = 1; n < 4; ++n) { // skip first point
		vert_tc_t const &v(verts[start_ix+n]);
		range.union_with_pt(v.v);
		min_eq(tc_lo, v.t[0]);
		max_eq(tc_hi, v.t[0]);
	}
	float const width(range.get_sz_dim(dim)), width_signed((dir ? 1.0 : -1.0)*width), dtc(tc_hi - tc_lo);
	float const clip_vlo(range.d[dim][!dir] + lo_val*width_signed), clip_vhi(range.d[dim][!dir] + hi_val*width_signed);
	float const clip_tlo(tc_lo + lo_val*dtc), clip_thi(tc_lo + hi_val*dtc);
	assert(width > 0.0);
	assert(dtc   > 0.0);
	
	for (unsigned n = 0; n < 4; ++n) {
		vert_tc_t &v(verts[start_ix+n]);
		if      (v.v[dim] == range.d[dim][!dir]) {v.v[dim] = clip_vlo; v.t[0] = clip_tlo;}
		else if (v.v[dim] == range.d[dim][ dir]) {v.v[dim] = clip_vhi; v.t[0] = clip_thi;}
	}
	return clip_vlo;
}
template<typename T> void add_sign_text_verts(string const &text, cube_t const &sign, bool dim, bool dir, colorRGBA const &color,
	vector<T> &verts_out, float first_char_clip_val, float last_char_clip_val, bool include_space_chars, bool invert_z)
{
	float const height(sign.dz()), z_sign(invert_z ? -1.0 : 1.0);
	bool const no_shrink(text == "+"); // hospital "+" sign
	assert(!text.empty());
	assert(height > 0.0);
	cube_t ct(sign);

	if (no_shrink) { // expand to fill the entire height
		ct.expand_in_z(0.7*height);
	}
	else { // text area is slightly smaller than full cube
		ct.expand_in_dim(!dim, -0.10*sign.get_sz_dim(!dim));
		ct.expand_in_dim(2,    -0.05*height);
	}
	vector3d col_dir, normal;
	bool const ldir(dim ^ dir);
	col_dir[!dim] = (ldir ? 1.0 : -1.0);
	normal [ dim] = (dir  ? 1.0 : -1.0);
	static vector<vert_tc_t> verts;
	verts.clear();
	point pos;
	pos[dim] = ct.d[dim][dir] + (dir ? 1.0 : -1.0)*0.2*ct.get_sz_dim(dim); // shift away from the front face to prevent z-fighting
	gen_text_verts(verts, pos, text, 1.0, col_dir, z_sign*plus_z, 1, include_space_chars); // use_quads=1
	assert(!verts.empty());
	if (last_char_clip_val  > 0.0) {clip_char_quad(verts, verts.size()-4, !dim, ldir, 0.0, 1.0-last_char_clip_val);}

	if (first_char_clip_val > 0.0) {
		float const left_edge(clip_char_quad(verts, 0, !dim, ldir, first_char_clip_val, 1.0)), shift(pos[!dim] - left_edge);
		for (vert_tc_t &v : verts) {v.v[!dim] += shift;} // shift so that left edge of text aligns with left edge of the sign
	}
	cube_t text_bcube(verts[0].v);
	for (auto i = verts.begin()+2; i != verts.end(); i += 2) {text_bcube.union_with_pt(i->v);} // only need to include opposite corners
	float const width_scale(ct.get_sz_dim(!dim)/text_bcube.get_sz_dim(!dim)), height_scale(ct.dz()/text_bcube.dz());
	if (dot_product(normal, cross_product((verts[1].v - verts[0].v), (verts[2].v - verts[1].v))) < 0.0) {std::reverse(verts.begin(), verts.end());} // swap vertex winding order
	color_wrapper const cw(color);
	typename T::normal_type const nc(normal); // vector3d or norm_comp
	unsigned num_newlines(0);

	for (char c : text) { // count newlines
		if (c == '\n') {++num_newlines;}
	}
	float const tz1(ct.d[2][invert_z] + z_sign*ct.dz()*num_newlines/(num_newlines+1));

	for (auto i = verts.begin(); i != verts.end(); ++i) {
		i->v[!dim] = i->v[!dim]*width_scale + ct.d[!dim][!ldir]; // line
		i->v.z     = i->v.z*height_scale + tz1; // column
		verts_out.emplace_back(i->v, nc, i->t[0], i->t[1], cw);
	}
}
template void add_sign_text_verts(string const &text, cube_t const &sign, bool dim, bool dir, colorRGBA const &color, 
	vector<vert_norm_comp_tc_color> &verts_out, float first_char_clip_val, float last_char_clip_val, bool include_space_chars, bool invert_z);
template void add_sign_text_verts(string const &text, cube_t const &sign, bool dim, bool dir, colorRGBA const &color,
	vector<vert_norm_tc_color     > &verts_out, float first_char_clip_val, float last_char_clip_val, bool include_space_chars, bool invert_z);

void add_sign_text_verts_both_sides(string const &text, cube_t const &sign, bool dim, bool dir, vect_vnctcc_t &verts) {
	assert(!text.empty());
	rand_gen_t rgen;
	rgen.set_state(text.size(), text.front()); // use text string as a random seed for the color
	colorRGBA const color(choose_sign_color(rgen)); // non-emissive
	add_sign_text_verts(text, sign, dim, dir, color, verts, 0.0, 0.0, 0); // no clipping or space chars
}

void add_room_obj_sign_text_verts(room_object_t const &c, colorRGBA const &color, vector<vert_norm_comp_tc_color> &verts_out) {
	add_sign_text_verts(get_sign_text(c), c, c.dim, c.dir, color, verts_out);
}

void count_sign_rows_cols(string const &text, unsigned &nrows, unsigned &ncols) {
	unsigned col_ix(0);
	nrows = 1; ncols = 0;

	for (char c : text) {
		if (c == '\n') {
			max_eq(ncols, col_ix);
			++nrows;
			col_ix = 0;
		}
		else {++col_ix;}
	}
	max_eq(ncols, col_ix); // for final row
}

void building_t::add_sign_text(roof_obj_t const &sign, vect_vnctcc_t &text_verts) const {
	bool const dim(sign.get_min_dim_xy());
	float const center_dim(sign.get_center_dim(dim));
	bool dir(bcube.get_center_dim(dim) < center_dim); // choose dir based on center of building; inexact, will check parts below
	cube_t test_cube(sign);
	test_cube.expand_by(sign.get_sz_dim(!dim)); // expand by sign width to include adjacency

	for (auto p = parts.begin(); p != get_real_parts_end(); ++p) { // find part attached to the sign
		if (p->intersects(sign)) {dir = (p->get_center_dim(dim) < center_dim); break;}
	}
	unsigned text_verts_start(text_verts.size());
	cube_t text_bcube(sign);
	text_bcube.expand_in_dim(dim, 0.1*sign.get_sz_dim(dim)); // expand outward a bit to reduce Z-fighting; doesn't seem to help much
	add_sign_text_verts_both_sides(get_sign_text(), text_bcube, dim, dir, text_verts);
	if (is_rotated()) {rotate_verts_range(*this, text_verts, text_verts_start);}
}

void building_t::set_rgen_state_for_building(rand_gen_t &rgen) const {
	rgen.set_state((mat_ix + parts.size()*12345 + 1), (name[0] - 'A' + 1));
	rgen.rand_mix();
}

unsigned building_t::get_street_house_number() const { // for signs, etc.
	if (address.empty()) return 0; // error?
	return stoi(address); // street number should be first in the address
}

void building_t::add_exterior_door_items(rand_gen_t &rgen) { // mostly signs; added as interior objects
	// Note: these are interior items drawn on the exterior and expect interior lights, so they won't get sunlight;
	// but we want to generate these dynamically rather than statically because each sign text character is a separate quad
	if (is_house) { // maybe add welcome sign and add doorbell
		if (doors.empty()) return; // shouldn't happen
		ext_door_t const &front_door(doors.front());
		add_doorbell_lamp_and_porch_items(front_door, rgen);

		if ((rgen.rand() & 3) == 0) { // add a welcome sign to 25% of houses
			add_sign_by_door(front_door, 1, "Welcome", choose_sign_color(rgen), 0); // front door only, outside
		}
		else if (!name.empty() && name.back() != 's' && (rgen.rand() & 3) == 0) { // add a name sign to 25% of remaining houses
			add_sign_by_door(front_door, 1, ("The " + name + "s"), choose_sign_color(rgen), 0); // front door only, outside
		}
		else if (!address.empty() && rgen.rand_bool()) { // add a house number sign
			add_sign_by_door(front_door, 1, to_string(get_street_house_number()), choose_sign_color(rgen), 0); // front door only, outside
		}
	}
	else if (is_restaurant()) { // neither a house nor an office building
		if (doors.empty()) return; // shouldn't happen
		ext_door_t const &front_door(doors.front());
		add_sign_by_door(front_door, 1, name, choose_sign_color(rgen), 0); // front door only, outside
	}
	else if (is_restroom()) {} // no sign
	else { // office building; add signs
		float const floor_spacing(get_window_vspace());
		vect_room_object_t &objs(interior->room_geom->objs);

		if (!name.empty()) {
			// Note: these will only appear when the player is close to city office building exterior doors
			colorRGBA const &sign_color(choose_sign_color(rgen));

			for (ext_door_t const &d : doors) {
				if (d.to_courtyard || !d.is_ground_floor()) continue; // courtyard/walkway/roof door is not an exit
				if (d.type != tquad_with_ix_t::TYPE_BDOOR)  continue; // office front doors only (not back door, roof, etc.)
				add_sign_by_door(d, 1, name, sign_color, 0); // outside name plate sign, not emissive
			}
			if (has_mall() && interior->mall_info->city_elevator_ix >= 0) { // add sign above the exterior elevator entrance
				float const mall_floor_spacing(get_mall_floor_spacing());

				if (mall_floor_spacing > 1.4*floor_spacing) { // we have space for a sign
					elevator_t const &e(get_elevator(interior->mall_info->city_elevator_ix));
					float const width(e.get_sz_dim(!e.dim)), zc(e.z2() - 0.75*(mall_floor_spacing - floor_spacing));
					float const front_face(e.d[e.dim][e.dir] + (e.dir ? 1.0 : -1.0)*(0.25*get_wall_thickness() + 0.1*width)); // extend out by exterior wall width
					cube_t c(e);
					set_wall_width(c, zc, 0.1*width, 2 ); // Z
					c.expand_in_dim(!e.dim, -0.2*width); // shrink width
					c.d[e.dim][!e.dir] = front_face;
					c.d[e.dim][ e.dir] = front_face + (e.dir ? 1.0 : -1.0)*0.01*width; // set thickness
					unsigned const flags(RO_FLAG_LIT | RO_FLAG_NOCOLL | RO_FLAG_EXTERIOR);
					objs.emplace_back(c, TYPE_SIGN, interior->ext_basement_hallway_room_id, e.dim, e.dir, flags, 1.0, SHAPE_CUBE, sign_color); // lit
					objs.back().obj_id = register_sign_text("MALL");
				}
			}
		}
		if (is_parking() && !interior->parking_entrance.is_all_zeros()) { // add parking structure entrance signs
			cube_with_ix_t const &entrance(interior->parking_entrance);
			bool const dim(entrance.ix >> 1), dir(entrance.ix & 1);
			float const wall_face(entrance.d[dim][dir]), center(entrance.get_center_dim(!dim));
			float const sign_z1(entrance.z2() + 0.04*floor_spacing), sign_height(0.2*floor_spacing), sign_depth(0.1*sign_height);
			cube_t signs(entrance);
			set_cube_zvals(signs, sign_z1, sign_z1+sign_height);
			signs.d[dim][!dir] = wall_face;
			signs.d[dim][ dir] = wall_face + (dir ? 1.0 : -1.0)*sign_depth;
			unsigned const flags(RO_FLAG_NOCOLL | RO_FLAG_EXTERIOR);
			colorRGBA const &sign_color(choose_sign_color(rgen));

			for (unsigned d = 0; d < 2; ++d) {
				cube_t sign(signs);
				sign.d[!dim][!d] = center;
				sign.expand_in_dim(!dim, -0.25*sign.get_sz_dim(!dim)); // shrink
				objs.emplace_back(sign, TYPE_SIGN, 1, dim, dir, flags, 1.0, SHAPE_CUBE, sign_color); // room_id=1
				objs.back().obj_id = register_sign_text((bool(d) ^ dim ^ dir) ? "Exit" : "Enter");
			} // for d
			// add a clearance sign
			cube_t sign(entrance);
			sign.z1() = entrance.z2() - 0.65*sign_height;
			sign.d[dim][!dir] = wall_face - (dir ? 1.0 : -1.0)*sign_depth;
			sign.expand_in_dim(!dim, -0.25*sign.get_sz_dim(!dim)); // shrink
			objs.emplace_back(sign, TYPE_SIGN, 1, dim, dir, (flags | RO_FLAG_HANGING), 1.0, SHAPE_CUBE, DK_RED); // room_id=1
			objs.back().obj_id = register_sign_text("Clearance 7\'-0\"");
			// add vertical parking sign
			bool const side(center < bcube.get_center_dim(!dim));
			set_cube_zvals(sign, (entrance.z1() + 0.45*floor_spacing), (entrance.z2() + 0.35*floor_spacing));
			set_wall_width(sign, (entrance.d[!dim][side] + (side ? 1.0 : -1.0)*0.25*floor_spacing), 0.006*floor_spacing, !dim);
			sign.d[dim][!dir] = wall_face;
			sign.d[dim][ dir] = wall_face + (dir ? 1.0 : -1.0)*0.1*floor_spacing; // extend out
			unsigned const obj_id(register_sign_text("P\nA\nR\nK\nI\nN\nG")); // Note: will be center aligned

			for (unsigned d = 0; d < 2; ++d) { // add twice for text on both sides
				objs.emplace_back(sign, TYPE_SIGN, 1, !dim, d, (flags | RO_FLAG_HANGING | RO_FLAG_ADJ_TOP), 1.0, SHAPE_CUBE, WHITE); // room_id=1
				objs.back().obj_id = obj_id;
			}
		}
		if (!has_pri_hall() && rgen.rand_bool()) return; // place exit signs on buildings with primary hallways and 50% of other buildings
		bool const tall_room(is_industrial() || has_tall_retail());
		colorRGBA const exit_color(rgen.rand_bool() ? RED : GREEN);

		for (ext_door_t const &d : doors) {
			if (d.to_courtyard || d.to_roof) continue; // courtyard/roof door is not an exit
			if (!d.is_building_door())       continue; // roof door, etc.
			cube_t const door_bc(d.get_bcube());
			unsigned const sign_obj_ix(objs.size());
			if (!add_sign_by_door(d, 0, "Exit", exit_color, 1)) continue; // inside exit sign, emissive

			if (tall_room) { // maybe add horizontal bracket holding sign
				assert(sign_obj_ix < objs.size());
				room_object_t const &sign(objs[sign_obj_ix]);
				if (interior->ind_info && has_bcube_int(sign, interior->ind_info->sub_rooms)) continue; // inside a sub-room with a low ceiling, no bracket needed
				cube_t bracket(sign);
				set_cube_zvals(bracket, sign.z2(), sign.z2() + 0.5*sign.get_depth());
				bracket.d[sign.dim][!sign.dir] = door_bc.d[sign.dim][sign.dir]; // extend to the wall
				unsigned const skip_faces(~get_face_mask(sign.dim, !sign.dir)); // skip face against the wall
				objs.emplace_back(bracket, TYPE_METAL_BAR, sign.room_id, 0, 0, RO_FLAG_NOCOLL, sign.light_amt, SHAPE_CUBE, LT_GRAY, skip_faces);
			}
		} // for d
	}
}

bool check_int_part_range(cube_t const &c, vect_cube_t const &parts, vect_cube_t::const_iterator parts_end, float part_z2_match) {
	for (auto i = parts.begin(); i != parts_end; ++i) { // check for interior split edges
		if (i->z2() == part_z2_match && i->intersects_xy_no_adj(c)) return 1;
	}
	return 0;
}

void building_t::add_signs(vector<sign_t> &signs) const { // added as exterior city objects
	// house welcome and other door signs are currently part of the interior - should they be? I guess at least for secondary buildings, which aren't in a city
	if (is_house) { // add address sign above porch; should be 3-4 digits
		if (address.empty()) return; // address not set - not in a city
		if (street_dir == 0) return; // street_dir not set - shouldn't happen if address is set
		if (!has_porch())    return;
		cube_t porch_roof, sign;

		for (auto i = get_real_parts_end_inc_sec(); i != parts.end(); ++i) {
			if (i->contains_cube_xy(porch)) {porch_roof = *i; break;} // find the porch roof; should be the first part visited
		}
		assert(!porch_roof.is_all_zeros()); // must be found
		bool const dim(get_street_dim()), dir(get_street_side()); // direction to the road; should be on the exterior side of the porch
		float const sign_hwidth(0.08*porch.get_sz_dim(!dim)), sign_height(0.75*sign_hwidth), sign_depth(0.025*sign_height);
		if (porch_roof.dz() < sign_height) {set_cube_zvals(sign, (porch_roof.z2() - sign_height), porch_roof.z2());} // hang from the top edge of the porch roof
		else {set_wall_width(sign, porch_roof.zc(), 0.5*sign_height, 2);} // center on the porch roof
		set_wall_width(sign, porch.get_center_dim(!dim), sign_hwidth, !dim);
		sign.d[dim][!dir] = porch.d[dim][dir]; // back face
		sign.d[dim][ dir] = sign.d[dim][!dir] + (dir ? 1.0 : -1.0)*sign_depth; // front face
		assert(sign.is_strictly_normalized());
		signs.emplace_back(sign, dim, dir, to_string(get_street_house_number()), WHITE, BLACK, 0, 0, 1); // two_sided=0, emissive=0, small=1
		return;
	}
	if (is_hospital()) { // add hospital signs at front entrance(s)
		bool added_emergency(0);

		for (ext_door_t const &d : doors) {
			if (d.to_courtyard || !d.is_ground_floor()) break; // courtyard/walkway/roof door is not an exit, and neither are any doors placed after this
			if (d.type != tquad_with_ix_t::TYPE_BDOOR) continue; // roof or back door
			cube_t const bc(d.get_bcube());
			bool const dim(bc.dy() < bc.dx()), pref_dir((mat_ix + doors.size()) & 1); // initial/primary dir
			float const door_height(bc.dz()), sign_height(1.25*door_height), sign_width(0.5*sign_height), sign_thick(0.1*sign_width);
			vector3d const normal(d.get_norm()); // points away from the building
			cube_t sign;
			set_cube_zvals(sign, (ground_floor_z1 + 0.25*sign_height), (ground_floor_z1 + sign_height));
			set_wall_width(sign, (bc.get_center_dim(dim) + 1.5*door_height*normal[dim]), 0.5*sign_width, dim);
			static int sign_id(0);

			for (unsigned e = 0; e < 2; ++e) { // left and right of the door
				bool const dir(pref_dir ^ bool(e));
				vector3d const side_dir((dir ? 1.0 : -1.0)*cross_product(normal, plus_z));
				set_wall_width(sign, (bc.get_center_dim(!dim) + 1.0*door_height*side_dir[!dim]), 0.5*sign_thick, !dim);
				cube_t base(sign);
				set_cube_zvals(base, ground_floor_z1, sign.z1());
				base.expand_in_dim( dim, -0.25*sign_width);
				base.expand_in_dim(!dim, -0.25*sign_thick);
				// two_sided=1, emissive=0, small=0, scrolling=0, free_standing=1
				signs.emplace_back(sign, !dim, dir, "Hospital", colorRGBA(0.0, 0.25, 0.5), WHITE, 1, 0, 0, 0, 1, 0, base);
				signs.back().sign_id = sign_id; // make this pair unique
			} // for e
			++sign_id;

			if (!added_emergency) { // add red emergency sign centered above the first door; the back may be visible through a window on the floor above
				bool const dir(normal[dim] > 0.0);
				float const floor_spacing(get_window_vspace()), sign_z1(ground_floor_z1 + 1.1*floor_spacing), half_thick(0.01*floor_spacing);
				set_cube_zvals(sign, sign_z1, (sign_z1 + 0.14*floor_spacing));

				if (parts.front().z2() > sign.z2()) { // assume door is on first part and check for height; should always be true, since parts are > 1 floor
					// translate from front of door nearly to building wall
					set_wall_width(sign, (bc.get_center_dim( dim) + (half_thick - 0.45*get_wall_thickness())*normal[dim]), half_thick, dim); // thickness
					set_wall_width(sign,  bc.get_center_dim(!dim), 0.35*floor_spacing, !dim); // width
					signs.emplace_back(sign, dim, dir, "Emergency", RED, WHITE, 0, 1, 1); // two_sided=0, emissive=1, small=1
					added_emergency = 1;
				}
			}
		} // for d
		// what about placing hospital signs with arrows at intersections?
	} // end hospital
	else if (is_restroom()) { // add men/women signs next to doors
		float const floor_spacing(get_window_vspace()), sign_z1(ground_floor_z1 + 0.5*floor_spacing);
		float const sign_width(0.15*floor_spacing), sign_height(1.33*sign_width), sign_thick(0.02*sign_width), sign_offset(1.0*sign_width);
		colorRGBA const sign_color(0.13, 0.2, 0.43);
		cube_t sign;
		set_cube_zvals(sign, sign_z1, sign_z1+sign_height);

		if (street_side) { // doors at front; signs by the door
			bool is_mens(mw_restroom_side);

			for (tquad_t const &door : doors) {
				cube_t const door_bc(door.get_bcube());
				bool const dim(door_bc.dy() < door_bc.dx()), dir(bcube.get_center_dim(dim) < door_bc.get_center_dim(dim));
				bool const side(bcube.get_center_dim(!dim) < door_bc.get_center_dim(!dim));
				float const wall_pos(bcube.d[dim][dir]);
				sign.d[dim][!dir] = wall_pos;
				sign.d[dim][ dir] = wall_pos + (dir ? 1.0 : -1.0)*sign_thick;
				set_wall_width(sign, (door_bc.d[!dim][!side] + (side ? -1.0 : 1.0)*sign_offset), 0.5*sign_width, !dim);
				signs.emplace_back(sign, dim, dir, (is_mens ? "Men" : "Women"), sign_color, WHITE, 0, 0, 1); // two_sided=0, emissive=0, small=1
				is_mens ^= 1;
			} // for door
		}
		else { // doors at the ends, signs at the 4 corners
			bool const dim(bcube.dy() < bcube.dx()); // doors on longer dim, signs facing shorter dim

			for (unsigned dir = 0; dir < 2; ++dir) {
				float const wall_pos(bcube.d[dim][dir]);
				sign.d[dim][!dir] = wall_pos;
				sign.d[dim][ dir] = wall_pos + (dir ? 1.0 : -1.0)*sign_thick;

				for (unsigned side = 0; side < 2; ++side) {
					set_wall_width(sign, (bcube.d[!dim][!side] + (side ? 1.0 : -1.0)*sign_offset), 0.5*sign_width, !dim);
					signs.emplace_back(sign, dim, dir, ((mw_restroom_side ^ bool(side) ^ 1) ? "Men" : "Women"), sign_color, WHITE, 0, 0, 1); // two_sided=0, emissive=0, small=1
				}
			} // for dir
		}
		return;
	}
	if (name.empty ()) return; // no company name; shouldn't get here
	if (num_sides & 1) return; // odd number of sides, may not be able to place a sign correctly (but maybe we can check this with a collision test with conn?)
	if (half_offset || flat_side_amt != 0.0 || alt_step_factor != 0.0 || start_angle != 0.0) return; // not a shape that's guanrateed to reach the bcube edge
	bool const is_rotated_non_cube(is_rotated() && !is_cube());
	if (is_rotated_non_cube && has_complex_floorplan) return; // this case doesn't work
	rand_gen_t rgen;
	set_rgen_state_for_building(rgen);
	// find the highest part, widest if tied, and place the sign on top of it
	assert(!parts.empty());
	float part_zmax(bcube.z1()), best_width(0.0), wall_pos[2] = {}, center_pos(0.0);
	bool dim(0), pri_dir(rgen.rand_bool());
	auto parts_end((real_num_parts > 0) ? get_real_parts_end() : parts.end()); // if real_num_parts hasn't been set yet, assume it includes all parts (for non-city office buildings)

	for (auto i = parts.begin(); i != parts_end; ++i) {
		// skip non-square upper stacked parts of non-cube rotated buildings as they don't work correctly (require custom offset direction)
		if (is_rotated_non_cube && i->z1() > ground_floor_z1 && fabs(i->dx() - i->dy()) > get_wall_thickness()) continue;
		// choose max dim; or should we use dim from street_dir if set? but that would limit us for corner buildings
		bool const dmax(i->dx() < i->dy());
		float const width(i->get_sz_dim(dmax));
		
		if (i->z2() > part_zmax || (i->z2() == part_zmax && width > best_width)) {
			dim        = !dmax; // points in smaller dim
			part_zmax  = i->z2();
			best_width = width;
			center_pos = i->get_center_dim(!dim);
			UNROLL_2X(wall_pos[i_] = i->d[dim][i_];);
		}
	} // for i
	assert(best_width > 0.0);
	if (part_zmax - ground_floor_z1 < 1.5*get_window_vspace()) return; // no sign for single story building as it may overlap door sign and generally looks too large

	if (street_dir > 0) { // encoded as 2*dim + dir + 1; 0 is unassigned
		bool const sdim((street_dir - 1) >> 1), sdir((street_dir - 1) & 1);
		if (dim == sdim) {pri_dir = sdir;} // face the street if possible
	}
	string const sign_text(get_sign_text());
	bool sign_both_sides(rgen.rand_bool());
	bool const two_sided(!sign_both_sides && 0);
	bool const emissive(is_in_city && (is_hospital() ||       rgen.rand_float() < 0.65)); // city hospital signs are always emissive
	bool const scrolling(emissive && sign_text.size() >= 8 && rgen.rand_float() < 0.75);
	// non-cube buildings can have signs tangent to a point or curve and need proper connectors; also, only cube buildings have roof walls that connectors may clip through
	bool const add_connector(!is_cube());
	float const width(bcube.get_sz_dim(!dim)*(is_in_city ? 1.0 : 0.67)), sign_hwidth(0.5*min(0.8*best_width, 0.5*width)); // city office building signs are larger
	float const sign_height(4.0*sign_hwidth/(sign_text.size() + 2)), sign_depth(0.025*sign_height);
	colorRGBA const color(choose_sign_color(rgen, emissive));
	float sign_z1(part_zmax);
	if (!add_connector) {sign_z1 -= get_fc_thickness();} // shift down slightly to ensure some ext wall adjacency in case there's no roof wall; not enough to Z-clip on top floor
	cube_t sign;
	set_cube_zvals(sign, sign_z1, (sign_z1 + sign_height));
	set_wall_width(sign, center_pos, sign_hwidth, !dim);

	for (unsigned d = 0; d < 2; ++d) {
		bool const dir(pri_dir ^ bool(d));
		float const wpos(wall_pos[dir]);
		if (has_courtyard && wpos != bcube.d[dim][dir]) continue; // no signs in the courtyard
		sign.d[dim][!dir] = wpos;
		sign.d[dim][ dir] = wpos + (dir ? 1.0 : -1.0)*sign_depth;
		assert(sign.is_strictly_normalized());
		if (check_int_part_range(sign, parts, parts_end, part_zmax)) continue; // Note: intentionally skips the break below
		cube_t conn;

		if (add_connector) {
			conn = sign;
			conn.z2() = sign.z1() + 0.01*sign_height;
			conn.expand_in_dim(!dim, -0.94*sign_hwidth);
			conn.d[dim][!dir] = wpos - (dir ? 1.0 : -1.0)*(4.0*sign_depth + get_wall_thickness());
			conn.d[dim][ dir] = wpos;
			assert(conn.is_strictly_normalized());
		}
		signs.emplace_back(sign, dim, dir, sign_text, WHITE, color, two_sided, emissive, 0, scrolling, 0, 0, conn); // small=0, free_standing=0, in_skyway=0

		if (is_in_city && is_hospital()) { // add additional emissive red "+" signs to either side
			cube_t plus_sign(sign);

			for (unsigned e = 0; e < 2; ++e) {
				float const sign_end(sign.d[!dim][e]);
				plus_sign.d[!dim][!e] = sign_end;
				plus_sign.d[!dim][ e] = sign_end + (e ? 1.0 : -1.0)*sign_height; // make it a square "+"
				if (check_int_part_range(plus_sign, parts, parts_end, part_zmax)) continue;
				signs.emplace_back(plus_sign, dim, dir, "+", WHITE, RED, two_sided, 1, 0, 0, 0, 0, cube_t()); // emissive=1
			}
		}
		if (sign_both_sides) break; // one side only - done
	} // for d
}

void building_t::add_company_sign(rand_gen_t &rgen) {
	if (is_house || name.empty()) return; // shouldn't be called?
	if (is_in_city)               return; // already has a sign added as a city object
	if (!is_hospital() && !is_parking() && !is_police_stat() && rgen.rand_bool()) return; // only add sign 50% of the time for most building types
	vector<sign_t> signs;
	add_signs(signs); // should add office building rooftop signs only

	for (sign_t const &sign : signs) {
		assert(!sign.emissive && !sign.scrolling); // not supported
		assert(sign.text == get_sign_text());
		details.emplace_back(sign.bcube, ROOF_OBJ_SIGN);
		if (!sign.connector.is_all_zeros()) {details.emplace_back(sign.connector, ROOF_OBJ_SIGN_CONN);} // never added for this type of building?
	}
}

// interior (exit) or exterior signs
bool building_t::add_sign_by_door(ext_door_t const &door, bool outside, std::string const &text, colorRGBA const &color, bool emissive) {
	assert(!text.empty());
	cube_t const door_bcube(door.get_bcube());
	bool const dim(door_bcube.dy() < door_bcube.dx()), is_lg(is_restaurant());
	int const dir_ret(get_ext_door_dir(door_bcube, dim));
	if (dir_ret > 1) return 0; // not found, skip sign
	bool dir(dir_ret != 0);
	float const width(door_bcube.get_sz_dim(!dim)), height(door_bcube.dz());
	cube_t c(door_bcube);

	if (outside) { // outside, place above the door; larger for restaurants
		bool const maybe_stacked(real_num_parts > 1);
		c.z2() = door_bcube.z2() + 0.1*height;
		// clamp to top of first part; needed for 1 floor buildings;
		// reduce by another 5% for ground floor of stacked part to handle roof overhang/gutter; smaller for office buildings since their exterior doors are taller
		min_eq(c.z2(), (get_first_part().z2() - (maybe_stacked ? (is_house ? 0.05f : 0.01f) : 0.0f)*height));
	}
	else { // inside, place hanging near the top of the door
		c.z2() = c.z1() + get_floor_ceil_gap(); // right against the ceiling; applies to ground floor and walkway doors
	}
	c.z1() = c.z2() - 0.05*height;
	if (outside && is_lg && get_first_part().dz() > 1.5*get_window_vspace()) {c.z2() += 0.15*height;} // make it taller if large and has space
	float const sign_width(0.6*(text.size() + 2)*c.dz()), shrink(0.5f*(width - sign_width));
	c.expand_in_dim(!dim, -shrink);
	if (!outside) {dir ^= 1; c.translate_dim(dim, (dir ? 1.0 : -1.0)*0.1*height);} // move inside the building
	else {c.translate_dim(dim, (dir ? -1.0 : 1.0)*0.45*get_wall_thickness());} // translate from front of door nearly to building wall
	c.d[dim][dir] += (dir ? 1.0 : -1.0)*0.01*height; // front face

	if (outside) {
		for (auto p2 = get_real_parts_end_inc_sec(); p2 != parts.end(); ++p2) {
			if (p2->intersects(c)) return 0; // sign intersects porch roof, skip this building
		}
		if (!ext_steps.empty()) { // check for exterior stairs intersection
			cube_t test_cube(c);
			test_cube.expand_by(0.02*height);
			if (has_bcube_int(test_cube, ext_steps)) return 0;
		}
	}
	unsigned const flags(RO_FLAG_LIT | RO_FLAG_NOCOLL | (emissive ? RO_FLAG_EMISSIVE : 0) | (outside ? RO_FLAG_EXTERIOR : RO_FLAG_HANGING));
	vect_room_object_t &objs(interior->room_geom->objs);
	objs.emplace_back(c, TYPE_SIGN, 0, dim, dir, flags, 1.0, SHAPE_CUBE, color); // always lit; room_id is not valid
	objs.back().obj_id = register_sign_text(text);
	return 1;
}

void add_sign_outside_door(vect_room_object_t &objs, cube_t const &sign, string const &text, colorRGBA const &color, unsigned room_id, bool dim, bool dir, bool add_frame) {
	// Note: room_id is for the sign's room, not the hallway, though this doesn't seem to be a problem
	float const sign_light_amt(1.0); // assume well lit since it's in the hallway, not in the room that the sign is attached to
	unsigned const flags(RO_FLAG_NOCOLL | (add_frame ? RO_FLAG_HAS_EXTRA : 0));
	objs.emplace_back(sign, TYPE_SIGN, room_id, dim, dir, flags, sign_light_amt, SHAPE_CUBE, color); // technically should use hallway room_id
	objs.back().obj_id = register_sign_text(text);
}
void building_t::add_door_sign(string const &text, room_t const &room, float zval, unsigned room_id, bool no_check_adj_walls, cube_t const &avoid) {
	float const floor_spacing(get_window_vspace()), wall_thickness(get_wall_thickness()), half_wt(0.5*wall_thickness);
	point const part_center(get_part_for_room(room).get_cube_center()), room_center(room.get_cube_center());
	cube_t room_inner(room);
	room_inner.expand_by_xy(-2.0*wall_thickness);
	bool const dark_mode((interior->rooms.size() + interior->walls[0].size() + mat_ix) & 1); // random per-building; doors.size() can change as closets are added
	colorRGBA const text_color(dark_mode ? WHITE : DK_BLUE);
	bool const check_contained_in_room(!is_residential()); // apartment buildings and hotels always need room numbers
	bool const in_mall(has_mall() && room.is_ext_basement());
	auto const skip_door((interior->ext_basement_door_stack_ix >= 0) ? (interior->door_stacks.begin() + interior->ext_basement_door_stack_ix) : interior->door_stacks.end());
	vect_room_object_t &objs(interior->room_geom->objs);

	for (auto i = interior->door_stacks.begin(); i != interior->door_stacks.end(); ++i) {
		if (!i->is_connected_to_room(room_id)) continue;
		if (room_inner.contains_cube(*i))      continue; // skip interior door such as nested bathroom
		if (i == skip_door)                    continue; // skip extended basement door, since sign is likely not visible
		if (i->on_stairs)                      continue; // skip basement stairs door
		room_t const &conn_room(get_room(i->get_conn_room(room_id)));
		if (is_bathroom(conn_room.get_room_type(conn_room.get_floor_containing_zval(zval, floor_spacing)))) continue; // don't add sign in bathroom, it may be blocked by a stall
		bool const side(room_center[i->dim] < i->get_center_dim(i->dim));
		float const door_width(i->get_width()), side_sign(side ? 1.0 : -1.0);
		cube_t sign(*i);
		sign.translate_dim(i->dim, side_sign*0.5*wall_thickness); // move to outside wall
		bool const place_above_door(in_mall && get_mall_floor_spacing() > 1.25*floor_spacing && get_mall_concourse().intersects(sign));

		if (place_above_door) {
			set_cube_zvals(sign, zval+0.95*floor_spacing, zval+1.05*floor_spacing);
		}
		else {
			// put the sign toward the outside of the building when the door is centered because there's more space and more light; otherwise, center on the room
			float const door_offset(i->get_center_dim(!i->dim) - room_center[!i->dim]); // in width dim
			bool const shift_dir((fabs(door_offset) < wall_thickness) ? (room_center[!i->dim] < part_center[!i->dim]) : (door_offset > 0.0));
			float const shift_amt((shift_dir ? -1.0 : 1.0)*0.8*door_width);
			set_cube_zvals(sign, zval+0.55*floor_spacing, zval+0.6*floor_spacing); // high enough that it's not blocked by filing cabinets
			sign.translate_dim(!i->dim, shift_amt);
			
			// check interior windows for conference room, etc.; check for objects like commercial fridges in convenience stores
			if (overlaps_or_adj_int_window(sign) || (is_conv_store() && has_bcube_int(sign, objs))) {
				sign.translate_dim(!i->dim, -2.0*shift_amt); // try the other dir
				if (overlaps_or_adj_int_window(sign) || (is_conv_store() && has_bcube_int(sign, objs))) continue; // can't place sign here
			}
			if (has_bcube_int_no_adj(sign, interior->wall_clip_cubes)) continue; // don't place over clipped wall
		}
		if (cube_int_if_nonzero(sign, avoid)) continue; // blocked - skip
		unsigned const num_chars(text.size());
		float const sign_hwidth((0.05 + 0.03*min(num_chars, 6U))*(place_above_door ? 1.5 : 1.0)); // relative to door width
		sign.expand_in_dim(!i->dim, -(0.5 - sign_hwidth)*door_width); // shrink a bit
		sign.d[i->dim][side] += side_sign*0.06*wall_thickness; // make nonzero area; less than picture depth so that picture goes over sign

		// check for intersections with orthogonal walls; needed for inside corner offices and non-hallway floorplans;
		// skip this check for rooms that require signs such as bathrooms, and in cases where we know there are no inside corners
		if (!no_check_adj_walls && (interior->has_sec_hallways || !has_pri_hall())) {
			cube_t test_cube(sign);
			test_cube.translate_dim(i->dim, side_sign*0.1*wall_thickness); // move out in front of the current wall to avoid colliding with it (in case of T-junction)
			if (has_bcube_int(test_cube, interior->walls[!i->dim])) continue;
		}
		cube_t sign_pad(sign);
		sign_pad.expand_in_dim(i->dim, wall_thickness); // extend into the wall
		if (has_bcube_int(sign_pad, interior->elevators) || has_bcube_int(sign_pad, interior->stairwells)) continue; // check if blocked by side elevator or stairs
		// check if the sign is contained in room, including the side wall
		if (check_contained_in_room && (room.d[!i->dim][0]-half_wt > sign.d[!i->dim][0] || room.d[!i->dim][1]+half_wt < sign.d[!i->dim][1])) continue;
		add_sign_outside_door(objs, sign, text, text_color, room_id, i->dim, side, !dark_mode); // add_frame=!dark_mode
		if (is_apt_or_hotel() && zval > ground_floor_z1) break; // only add to the first (front) door; applies to above ground rooms, not basement or mall
	} // for i
}
void building_t::add_numbered_door_sign(string const &text, room_t const &room, float zval, unsigned room_id, unsigned floor_ix, bool no_check_adj_walls) {
	if (room.part_id > (have_part_overhang ? 1 : 0)) return; // only for the main/ground floor part and the overhang part
	if (floor_ix == 0) {++next_room_num[room.part_id];} // increment room number on starting floor; this means that rooms start at 1
	unsigned const room_num(100*get_door_number_floor_for_zval(zval) + (next_room_num[room.part_id] % 100)); // wrap room number > 99
	add_door_sign((text + std::to_string(room_num)), room, zval, room_id);
}
void building_t::add_office_door_sign(rand_gen_t rgen, room_t const &room, float zval, unsigned room_id) {
	string const name(gen_random_full_name(rgen));
	add_door_sign(name, room, zval, room_id); // will cache the name; maybe it shouldn't?
}
void building_t::add_door_sign_remove_existing(std::string const &text, room_t const &room, float zval, unsigned room_id, unsigned objs_start) {
	for (auto i = interior->room_geom->objs.begin()+objs_start; i != interior->room_geom->objs.end(); ++i) {
		if (i->type == TYPE_SIGN) {i->remove();}
	}
	add_door_sign(text, room, zval, room_id);
}

unsigned building_t::get_door_number_floor_for_zval(float zval) const { // starts at 1, not 0
	float const z1(has_retail() ? get_retail_room().z2() : ground_floor_z1); // above basement and retail
	return unsigned(max(0.0f, (zval - z1)/get_window_vspace())) + 1;
}

void building_t::add_out_or_order_sign(cube_t const &door_bc, bool dim, bool dir, unsigned room_id) {
	float const door_height(door_bc.dz()), door_width(door_bc.get_sz_dim(!dim)), z1(door_bc.z1() + 0.5*door_height), door_pos(door_bc.d[dim][dir]);
	cube_t sign;
	set_cube_zvals(sign, z1, z1+0.15*door_height);
	set_wall_width(sign, door_bc.get_center_dim(!dim), 0.2*door_width, !dim);
	sign.d[dim][!dir] = door_pos; // flush with the door
	sign.d[dim][ dir] = door_pos + (dir ? 1.0 : -1.0)*0.1*get_wall_thickness(); // extend outward
	add_sign_outside_door(interior->room_geom->objs, sign, "OUT OF\nORDER", BLACK, room_id, dim, dir, 0); // add_frame=0
}
void building_t::make_door_out_of_order(room_t const &room, float zval, unsigned room_id, door_stack_t const &ds) {
	for (unsigned dix = ds.first_door_ix; dix < interior->doors.size(); ++dix) {
		door_t &door(interior->doors[dix]);
		if (!ds.is_same_stack(door)) break; // moved to a different stack, done
		if (door.z1() > zval || door.z2() <= zval) continue; // wrong floor
		door.set_locked_unlockable();
		// add an out of order sign
		bool const dim(door.dim), dir(room.get_center_dim(dim) < door.get_center_dim(dim));
		add_out_or_order_sign(door.get_true_bcube(), dim, dir, room_id);
		break; // done
	} // for dix
}
void building_t::make_door_out_of_order(room_t const &room, float zval, unsigned room_id, unsigned door_stack_ix) {
	assert(interior && door_stack_ix < interior->door_stacks.size());
	make_door_out_of_order(room, zval, room_id, interior->door_stacks[door_stack_ix]);
}

city_flag_t create_flag(bool dim, bool dir, point const &base_pt, float height, float length, int flag_id=-1) {
	float const width(0.5*length), pradius(0.05*length), thickness(0.1*pradius), pole_top(base_pt.z + height);
	cube_t flag;
	set_cube_zvals(flag, (pole_top - width), pole_top);
	set_wall_width(flag, base_pt[dim], thickness, dim); // flag thickness
	flag.d[!dim][!dir] = base_pt[!dim] + (dir ? 1.0 : -1.0)*0.5*pradius; // starts flush with the pole inside edge
	flag.d[!dim][ dir] = base_pt[!dim] + (dir ? 1.0 : -1.0)*length; // end extends in dir
	return city_flag_t(flag, dim, dir, base_pt, pradius, flag_id);
}
void building_t::add_flags(vector<city_flag_t> &flags) { // non-const because flags are cached in buildings
	rand_gen_t rgen;
	set_rgen_state_for_building(rgen);

	if (is_house) {
		if (street_dir == 0) return; // street_dir not set
		if (rgen.rand_float() > 0.15) return; // add a flag 15% of the time
		bool const dim((street_dir-1)>>1), dir((street_dir-1)&1);
		cube_t part;

		for (auto i = parts.begin(); i != get_real_parts_end(); ++i) {
			if (i->d[dim][dir] == bcube.d[dim][dir]) {part = *i; break;} // find first part on front side of house
		}
		assert(!part.is_all_zeros());
		float const floor_spacing(get_window_vspace());
		if (part.dz() < 1.5*floor_spacing) return; // single floor; skip flag so that it doesn't block people, the door, etc.
		float const length(0.65*floor_spacing), width(0.5*length), pradius(0.03*length), thickness(0.1*pradius), pole_len(2.5*width);
		point base_pt;
		base_pt[ dim] = part.d[dim][dir];
		base_pt[!dim] = part.get_center_dim(!dim);
		base_pt.z     = part.z2() - 0.15*length;
		// flag sticks out and hangs vertically
		set_cube_zvals(exterior_flag, (base_pt.z - length), base_pt.z);
		set_wall_width(exterior_flag, base_pt[!dim], thickness, !dim); // flag thickness
		exterior_flag.d[dim][!dir] = base_pt[dim] + (dir ? 1.0 : -1.0)*(pole_len - width); // end near wall
		exterior_flag.d[dim][ dir] = base_pt[dim] + (dir ? 1.0 : -1.0)*pole_len; // far end
		flags.emplace_back(exterior_flag, !dim, dir, base_pt, pradius);
		return;
	}
	if (has_helipad || !skylights.empty()) return; // flag may block the helipad or skylight
	if (roof_type != ROOF_TYPE_SLOPE) return; // only sloped roofs, since the flag is more visible
	if (rgen.rand_float() < 0.25) return; // place a flag 75% of the time
	// we can place signs on roof of the tallest part, or on the ground next to the building, on on the building wall; here we add them to the roof
	// find the highest part, largest area if tied, and place the sign on top of it
	assert(!parts.empty());
	float best_area(0.0);
	bool dim(0);
	point base_pt(0.0, 0.0, bcube.z1());

	for (auto i = parts.begin(); i != get_real_parts_end(); ++i) {
		float const area(i->get_area_xy());
		if (i->z2() <= base_pt.z && !(i->z2() == base_pt.z && area > best_area)) continue; // not better
		dim       = (i->dy() < i->dx()); // points in smaller dim
		best_area = area;
		base_pt.assign(i->xc(), i->yc(), i->z2());
	} // for i
	if (best_area == 0.0) return; // no valid placement

	for (roof_obj_t const &ro : details) {
		if (ro.contains_pt_xy(base_pt)) return;
	}
	bool const dir(rgen.rand_bool());
	float const window_spacing(get_window_vspace()), length(1.0*window_spacing*rgen.rand_uniform(0.8, 1.25));
	// assume the tallest part has the roof that sets the bcube and place the flag with that height_add
	float const height_add(bcube.z2() - base_pt.z), height( 2.0*window_spacing*rgen.rand_uniform(0.8, 1.25) + height_add);
	flags.push_back(create_flag(dim, dir, base_pt, height, length, rgen.rand()));
	exterior_flag = flags.back().bcube; // maybe we don't need to cache this since it's on the roof, but it doesn't hurt
}

// must be here for store_texture_manager_t definition
building_mall_info_t:: building_mall_info_t() {}
building_mall_info_t::~building_mall_info_t() {}

struct rect_t {
	float x1, x2, z1, z2;
	rect_t(float x1_, float x2_, float z1_, float z2_) : x1(x1_), x2(x2_), z1(z1_), z2(z2_) {}
	bool operator==(rect_t const &r) const {return (x1 == r.x1 && x2 == r.x2 && z1 == r.z1 && z2 == r.z2);}
	bool valid() const {return (x1 < x2 && z1 < z2);}
};

class store_texture_manager_t { // simplified version of model3d texture_manager; for store clothing logos
	struct tex_params_t {
		string name;
		colorRGBA bg_color, text_color;
		rect_t fb, bb; // front and back text bounds
		unsigned style;

		tex_params_t(string const &n, colorRGBA const &bc, colorRGBA const &tc, rect_t const &fb_, rect_t const &bb_, unsigned s) :
			name(n), bg_color(bc), text_color(tc), fb(fb_), bb(bb_), style(s) {}
		bool operator==(tex_params_t const &tp) const {return (name == tp.name && bg_color == tp.bg_color && text_color == tp.text_color && style == tp.style);}
	};
	map<pair<string, unsigned>, unsigned> tex_map;
	vector<tex_params_t> pending;
	vector<vert_norm_comp_tc_color> verts;

	void create_texture(tex_params_t const &tp) {
		pair<string, unsigned> const map_key(tp.name, tp.style);
		if (tex_map.find(map_key) != tex_map.end()) return; // already created
		//highres_timer_t timer("Gen Logo Texture"); // ~0.3 ms
		unsigned const tsize = 1024;
		unsigned tid(0), fbo_id(0);
		// setup viewport and transforms
		glViewport(0, 0, tsize, tsize);
		fgMatrixMode(FG_PROJECTION);
		fgPushIdentityMatrix();
		fgOrtho(0.0, 1.0,  0.0, 1.0,  -1.0, 1.0);
		fgMatrixMode(FG_MODELVIEW);
		fgPushIdentityMatrix();
		// create texture and FBO; setup shader
		ensure_texture_loaded(tid, tsize, tsize, 0, 0); // mipmap=0 (too slow), nearest=0
		enable_fbo(fbo_id, tid);
		set_temp_clear_color(tp.bg_color);
		shader_t s;
		s.begin_simple_textured_shader(0.1); // min_alpha=0.1
		// draw text data
		verts.clear();

		for (unsigned i = 0; i < 2; ++i) { // {front, back}
			rect_t const &bnds(i ? tp.bb : tp.fb);
			if (!bnds.valid()) continue; // no text on this side
			cube_t const draw_area(bnds.x1, bnds.x2,  0.0, 0.0,  bnds.z1, bnds.z2);
			add_sign_text_verts(tp.name, draw_area, 1, 0, tp.text_color, verts);
		}
		for (auto &v : verts) {swap(v.v.y, v.v.z);} // swap Y with Z
		enable_blend();
		text_drawer::bind_font_texture();
		draw_quad_verts_as_tris(verts);
		disable_blend();
		s.end_shader();
		// restore state and cleanup
		restore_prev_mvm_pjm_state();
		disable_fbo();
		free_fbo(fbo_id);
		set_standard_viewport();
		tex_map[map_key] = tid; // cache in map
	}
public:
	void clear() {
		for (auto &kv : tex_map) {free_texture(kv.second);}
		tex_map.clear();
		pending.clear();
	}
	void create_pending_textures() {
		for (tex_params_t const &tp : pending) {create_texture(tp);} // Note: could reuse shaders across textures, but timing difference is negligible
		pending.clear();
	}
	bool bind_logo_texture(string const &name, colorRGBA const &bg_color, colorRGBA const &text_color, rect_t const &fb, rect_t const &bb, unsigned style) {
		// assumes names are unique, so no need to include color; but do need to include grid params as this differs per clothing item
		auto it(tex_map.find(make_pair(name, style)));

		if (it == tex_map.end()) { // not found, must create
			tex_params_t const tp(name, bg_color, text_color, fb, bb, style);
			if (pending.empty() || !(tp == pending.back())) {pending.push_back(tp);} // don't add duplicates
			select_no_texture(); // make it white until the logo texture is generated
			return 1;
		}
		unsigned const tid(it->second);
		if (tid == 0) return 0; // error?
		bind_2d_texture(tid);
		return 1;
	}
};

bool building_t::bind_custom_clothing_texure(room_object_t const &obj) const { // technically not const because this modifies a nested pointer
	if (obj.type == TYPE_CLOTHES && obj.has_extra() && has_mall() && is_shirt_model(obj) && get_room(obj.room_id).is_store()) {
		for (store_info_t const &s : interior->mall_info->stores) {
			if (s.room_id != obj.room_id) continue;
			if (!interior->mall_info->tmgr) {interior->mall_info->tmgr.reset(new store_texture_manager_t);}
			bool const is_long(is_long_shirt_model(obj)); // else short
			rect_t const fb(is_long ? rect_t(0.40, 0.64,  0.28, 0.38) : rect_t(0.15, 0.45,  0.80, 0.90));
			rect_t const bb(is_long ? rect_t(0.40, 0.64,  0.76, 0.86) : rect_t(0.59, 0.89,  0.33, 0.43));
			return interior->mall_info->tmgr->bind_logo_texture(s.name, WHITE, s.logo_color, fb, bb, is_long);
		} // for s
	}
	return 0; // no texture bound
}
void building_t::create_pending_textures() const { // technically not const because this modifies a nested pointer
	if (has_mall() && interior->mall_info->tmgr) {interior->mall_info->tmgr->create_pending_textures();}
}
void building_t::clear_clothing_textures() const {
	if (interior && interior->mall_info && interior->mall_info->tmgr) {interior->mall_info->tmgr->clear();}
}


