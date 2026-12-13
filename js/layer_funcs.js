"use strict";
// Fuctions used to generate layers

/// Generates all the layers on the screen
function generate_screen(update)
{		
	if(update != false && model.update_model_needed == true && inter.page_name){
		let na = inter.page_name;
		let tree = na.split("->");
	
		if((tree[0] == "Model" && tree[1] == "Parameters") ||
			(tree[0] == "Simulation" && tree[1] == "Parameters") ||
			(tree[0] == "Simulation" && tree[1] == "Setup") ||
			(tree[0] == "Inference" && tree[1] == "Prior") ||
			(tree[0] == "Inference" && tree[1] == "Data") ||
			(tree[0] == "Post. Simulation" && tree[1] == "Parameter Mult.") ||
			(tree[0] == "Simulation" && tree[1] == "Generate Data")){
			model.update_model_needed = false;
			start_worker("UpdateModel");
		}
	}

	let factor = 1; if(inter.printing) factor = print_scale_factor;
	
	let w = window.innerWidth*factor;
	let h = window.innerHeight*factor;

	let width = w, height = h;
	inter.canw = width, inter.canh = height;

	if(height < 538*factor) height = 538*factor; 
	if(width < 917*factor) width = 917*factor;

	if(inter.canvas){
		inter.canvas.width = width;
		inter.canvas.height = height;
	}
	
	page_char_hei = page_char_hei_aim;
	let ratio = page_char_wid/page_char_hei;
	let wid_show = Math.round(height*ratio);
	let hei_show = height;
	
	let mar = 22;
	if(wid_show > width-mar){
		wid_show = width-mar; 
		ratio = wid_show/height;
		page_char_hei = page_char_wid/ratio;
	}

	inter.sca = wid_show/page_char_wid;

	model.get_label_info_all();

	inter.over = {};
	
	inter.layer = [];

	turn_off_cursor_flash();

	reset_textbox_store();
	
	inter.corner_but = false;

	add_layer("Screen",0,0,width/inter.sca,height/inter.sca,{});

	purge_textbox_store();

	inter.over = get_button_over(inter.mx,inter.my);

	for(let l = 0; l < inter.layer.length; l++){
		inter.layer[l].plot_buttons();
	}

	start_cursor_flash();

	plot_screen();

	process_after_load();

	process_page_ele();
}


/// Processes any operation after loading a page
function process_after_load()
{
	let al = copy(inter.after_load);
	if(al.type){
		if(!lay_exist("LoadingSymbol")){	
			inter.after_load = {};
			select_page_button(al);
		}
	}
}


/// Updates the model and then does some action
function update_do_after(op)
{
	start_worker("UpdateModel",op);
}


/// Determines if a layers exists
function layer_exist(te)
{
	if(find(inter.layer,"name",te) != undefined) return true;
	return false;
}


/// Determines if the mouse is within a specied layer
function within_layer(name)
{
	let lay = get_lay(name);
	
	if(inter.mx > lay.x && inter.mx < lay.x+lay.dx && inter.my > lay.y && inter.my < lay.y+lay.dy){
		return true;
	}		
	return false;
}


/// Prints the names of all the layers (for diagnostic purposes)
function print_layer()
{
	error("");
	error("LAYER NAMES:");
	for(let l = 0; l < inter.layer.length; l++){
		error(l+": "+inter.layer[l].name);
	}
}


/// Add a layer to the screen
function add_layer(na,x,y,dx,dy,op)
{
	x = nearest_pixel(x); y = nearest_pixel(y); 
	
	switch(na){
	case "Dropdown":
		dx = nearest_pixel(dx); dy = nearest_pixel(dy);
		break;
	}
	
	inter.layer.push(new Layer(na,x,y,dx,dy,op));

	let lay = inter.layer[inter.layer.length-1];
	
	let opnew = {lay:lay, style:"Grey", position:"right"};
	let wid = scroll_width;

	switch(na){
	case "HelpContent": 
		if(inter.help.show_datatable == true || inter.help.script != undefined){
			wid = scroll_width*0.8;
		}
		else{
			opnew.style = "White"; wid = scroll_width*0.8;
		}
		break;
	case "EquationAddQuantity": opnew.style = "White"; wid = scroll_width*0.8; break;
	case "BubbleScrollable": opnew.style = "Bubble"; wid = scroll_width*0.8; break;
	case "BubbleScrollable2": opnew.style = "Bubble"; wid = scroll_width*0.8; break;
	case "Menu": opnew.style = "White"; wid = scroll_width*0.8; opnew.position = "left"; break;
	case "RightBotMenu": case "RightMidMenu": opnew.style = "TextBox"; wid = scroll_width*0.8; break;
	case "DropdownOptions": opnew.style = "TextBox"; wid = scroll_width*0.8; break;
	case "TextBox": opnew.style = "TextBox"; wid = scroll_width*0.8; break;
	case "UpperMenu": opnew.style = "TabSlider"; wid = scroll_width*0.7; break;
	case "Input": wid = 0; break;
	}

	lay.inner_dx = lay.dx;
	
	lay.initialise_buttons();

	lay.inner_dy = lay.dy;

	if(lay.invisible == true) return;

	switch(lay.name){
	case "Main": case "Compartment": case "Transition": 
		if(tab_name() == "Model" && subtab_name() == "Compartments") na = "NoScroll";
		break;
	
	case "Annotation": case "AnnotationMap": case "PointLabel":
	case "GraphCompartments": case "GraphTransitions": case "GraphAnnotations":
		na = "NoScroll";
		break;
	}

	switch(na){
	case "Yscroll": case "Xscroll": case "CornerScroll": case "NoScroll": case "Menu":case "Expand": case "GraphCompartments": case "GraphTransitions":
	case "Help": 
		break;

	default:
		let box = get_but_box(lay.but);

		if(((lay.name == "BubbleScrollable" || lay.name == "BubbleScrollable2") && box.ymax > lay.dy-0.7) || box.ymax > lay.dy+0.05){
			lay.y_scroll = true;
			if(opnew.position == "right") lay.inner_dx -= wid;
			lay.initialise_buttons();

			box = get_but_box(lay.but);
			if(box.xmax > lay.inner_dx && lay.name != "TextBox"){
				lay.x_scroll = true;
				lay.inner_dy -= wid;
				lay.initialise_buttons();
			}
		}
		else{
			if(box.xmax > lay.dx+TINY){
				switch(na){
				case "RightMidMenu": case "RightMenu": case "RightBotMenu": break;
				default:
					lay.x_scroll = true;
					lay.inner_dy -= wid;
					lay.initialise_buttons();
					break;
				}
			}
		}

		if(lay.y_scroll == true){
			let xpos = x+lay.dx-wid;

			if(opnew.position != "right") xpos = x-wid;
	
			add_layer("Yscroll",xpos,y,wid,lay.dy,opnew);
		}

		if(lay.x_scroll == true){
			add_layer("Xscroll",x,y+dy-wid,dx,wid,opnew);
		}
		
		if(lay.y_scroll == true && lay.x_scroll == true){
			add_layer("CornerScroll",x+dx-wid,y+dy-wid,wid,wid,opnew);
		}
	}
}


/// Shifts a layer to a given location
function shift_layer(name,x,y)
{
	let l = find(inter.layer,"name",name);
	let lay_sc = inter.layer[l];
	let dx = x-lay_sc.x, dy = y-lay_sc.y;

	lay_sc.x += dx;
	lay_sc.y += dy;
	if(l < inter.layer.length-1){
		let lay = inter.layer[l+1];
		if(lay.name == "Yscroll"){
			lay.x += dx;
			lay.y += dy;
		}
	}
}


/// Scrolls a layer by a certain amount
function scroll_layer(name,dy)
{
	let l = find(inter.layer,"name",name);
	let lay_sc = inter.layer[l];
	if(l < inter.layer.length-1){
		let lay = inter.layer[l+1];
		if(lay.name == "Yscroll"){
			change_scroll(dy,lay.but[0],"page_shift");
			replot_layer("Yscroll");
			replot_layer("GraphContent");
		}
	}
}


/// Scrolls the layer such that the last button can be viewed
function scroll_view_last_button(lay_name)
{
	let lay = get_lay(lay_name);

	let i = lay.but.length-1; while(i > 0 && lay.but[i].type == "TableSlider") i--;
	
	scroll_to_view(lay,lay.but[i]);
}


/// Shifts the scroll location of a layer such that a button can be observed
function scroll_to_view(lay,bu)
{
	let mar = 1;

	if(lay.x_scroll == true){
		let dx = 0;
		if(bu.x-lay.x_shift < mar) dx = bu.x-lay.x_shift - mar;
		if(bu.x+bu.dx-lay.x_shift > lay.inner_dx-mar){
			dx = bu.x+bu.dx-lay.x_shift - (lay.inner_dx-mar);
		}
		
		if(dx != 0){
			let l = lay.index;
			let ll = l+1;
			if(inter.layer[ll].name != "Xscroll") ll++;
			if(inter.layer[ll].name != "Xscroll") error("Cannot find scroll layer");
			else{
				change_scroll(dx,inter.layer[ll].but[0],"page_shift");
			}
		}
	}
	
	if(lay.y_scroll == true){
		let dy = 0;
		if(bu.y-lay.y_shift < mar) dy = bu.y-lay.y_shift - mar;
		if(bu.y+bu.dy-lay.y_shift > lay.inner_dy-mar){
			dy = bu.y+bu.dy-lay.y_shift - (lay.inner_dy-mar);
		}
		
		if(dy != 0){
			let l = lay.index;
			let ll = l+1;
			if(inter.layer[ll].name != "Yscroll") ll++;
			if(inter.layer[ll].name != "Yscroll") error("Cannot find scroll layer");
			else{
				change_scroll(dy,inter.layer[ll].but[0],"page_shift");
			}
		}
	}
}


/// Operates the up and down scroll buttons
function change_scroll(sign,bu,op)
{
	let pos = inter.scroll_position[bu.scroll_ref];

	let sh = pos.shift;
	
	switch(op){
	case "wheel":
		sh += 0.04*sign;
		break;
		
	case "page_shift":
		sh += sign;
		break;
		
	case "page_set":
		sh = sign;
		break;
		
	default:
		if(pos.discretise == true) sh += sign*get_font_info().lh;
		else sh += 0.8*sign*pos.max*bu.frac;
		break;
	}
	
	if(sh < 0) sh = 0;
	if(sh > pos.max*(1-pos.frac)) sh = pos.max*(1-pos.frac);

	pos.shift = sh;
}


/// Removes selected text
function remove_selection(te)
{
	let cur = inter.cursor;
	if(cur.select_pos != undefined){
		if(cur.i > cur.select_pos){
			te = te.substr(0,cur.select_pos)+te.substr(cur.i)
			cur.i = cur.select_pos;
		}
		else{
			te = te.substr(0,cur.i)+te.substr(cur.select_pos);
		}
	}
	cur.select_pos = undefined;

	return te;
}


/// Actiaved when the mouse moves and the cursor is active
function drag_cursor(x,y)
{
	let cur = inter.cursor;
	let cur_over;
	
	if(cur.l != undefined){		
		let lay = inter.layer[cur.l];
		
		let over_new = get_button_over(x,y);
	
		let l = over_new.layer;
		
		if(l == cur.l){ // Selects based on being over a character
			let i = over_new.i;
		
			let lay = inter.layer[l];
			let bu = lay.but[i];
			
			cur_over = bu.i;
		}
		else{   // Selects based on mouse being outside area
			let sh_x = lay.x-lay.x_shift;
			let sh_y = lay.y-lay.y_shift;

			cur_over = 0;
			let dist = LARGE;
			let last;
			for(let i = 0; i < lay.but.length; i++){
				let bu = lay.but[i];
				if(bu.ac == "PositionCursor" && bu.ac){
					if(y >= sh_y+bu.y && y <= sh_y+bu.y+bu.dy){
						let d = (x-(sh_x+bu.x))*(x-(sh_x+bu.x));
						if(d < dist){
							dist = d; cur_over = bu.i;
						}
					}
					last = i;
				}
			}
			
			if(cur_over == 0 && last != undefined){	
				let bu = lay.but[last];
				if(y >= sh_y+bu.y+bu.dy) cur_over = bu.i;
			}
		}

		if(cur_over != undefined){
			if(cur_over != cur.select_pos){
				cur.i = cur_over;
				cur.select_pos = cur.click_pos;
				lay.ensure_cursor_in_view();
				
				lay.plot_buttons();
				plot_screen();
			}
		}
	}
}		
				

/// Gets selected text
function get_selected_text()
{
	let cur = inter.cursor;
	if(cur.i == undefined) return "";

	let te = inter.layer[cur.l].get_text_from_source();
	if(cur.select_pos < cur.i){
		return te.substr(cur.select_pos, cur.i-cur.select_pos);
	}
	else{
		return te.substr(cur.i,cur.select_pos-cur.i);
	}
}	


/// When unfocusing cursor it checks to find errors in box
function unfocus_check()
{
	let l = inter.cursor.l;
	if(l != undefined){
		let lay = inter.layer[l];
		if(lay){
			let source = lay.op.source;
				
			if(source != undefined && input_error(source) == true){
				let ref = lay.op.source.ref;
				let sto = inter.textbox_store;
		
				let i = 0; while(i < sto.length && sto[i].ref != ref) i++;
				if(i < sto.length){
					let warn_before = sto[i].warning;
					check_error_textbox2(sto[i]);
					if(sto[i].warning != warn_before) return true;
				}
			}
		}
	}
	return false;
}	
		
		
/// Given a source works out if there is already a warning
function input_error(source)
{
	let k = find(inter.textbox_store,"ref",source.ref);
	if(k != undefined){
		let sto = inter.textbox_store[k];
		if(sto.warning != undefined && sto.warning != "") return true;
	}
		
	return false;
}

				
/// Switches off the cursor if it is on
function turn_off_cursor()
{
	turn_off_cursor_flash(); 
	inter.cursor = {};
}


/// Turns off the regular interval uded to initiate a cursor flash
function turn_off_cursor_flash()
{
	for(let i = 0; i < inter.interval_store.length; i++){
		clearInterval(inter.interval_store[i]);
	}
	inter.interval_store=[];
}


/// Starts the cursor flashing
function start_cursor_flash()
{
	if(inter.cursor.i == undefined) return;
	
	turn_off_cursor_flash();

	inter.interval_store.push(setInterval(
		function (){ 
			let cur = inter.cursor;
			
			if(cur == undefined) inter.cursor.interval = undefined;
			else{
				if(cur.i != undefined){
					cur.on = 1-cur.on;
					if(inter.layer[cur.l] == undefined) inter.cursor.interval = undefined;
					else{
						inter.layer[cur.l].plot_buttons();
						plot_screen();
					}
				}
			}
		}, 500));
}


/// Resets the curson (so it is displayed)
function reset_cursor()
{
	let cur = inter.cursor;
	cur.on = 1;
	
	generate_screen();
}


/// Constructs the different layers on the screen
function add_screen_buts(lay)
{
	let x1 = nearest_pixel(lay.dx/2-page_char_wid/2);
	let x2 = x1 + nearest_pixel(menu_width);
	let x3 = nearest_pixel(lay.dx/2+page_char_wid/2);
	let y1 = nearest_pixel(0.5);
	
	let y2 = lay.dy-y1;
	let y3 = lay.dy-y1;
	let y4 = lay.dy-y1;

	let ya = 1.5;
	let yb = 5;
	let yc = y2-0.5;

	let show_model = model.get_show_model();
	
	let so = edit_source;
	let type = so.type;
	
	let loading = loading_sym();

	if(loading == true || model.show_warning() == true){
		if(loading == true) add_layer("Blank",x2,y1,x3-x2,y2-y1,{});	
		else add_layer("ShowWarning",x2,y1,x3-x2,y2-y1,{});
	}
	else{
		if(inter.edit_param.type != undefined || inter.edit_Amatrix.i != undefined ||
			inter.edit_Xvector.i != undefined || inter.view_graph.value != undefined ||
			(type != undefined && so.table_loaded != false && so.edit_spec != true)){
			
			if(so.type != undefined && so.table_loaded == undefined){
				switch(so.type){
				case "Init. Pop.": add_layer("EditInitPop",x2,y1,x3-x2,y2-y1,{}); break;
				default: error("Should not be here"); break;
				}
			}
			else{
				if(so.load_datatable == true && so.data_table_use != undefined){
					add_layer("EditTable",x2,y1,x3-x2,y2-y1,{});
				}	
				else{
					let type = inter.edit_param.type;
					if(type != undefined){
						add_layer("EditParam",x2,y1,x3-x2,y2-y1,{type:type});
					}
					
					if(inter.edit_Amatrix.i != undefined){
						add_layer("EditAmatrix",x2,y1,x3-x2,y2-y1,{});
					}
					
					if(inter.edit_Xvector.i != undefined){
						add_layer("EditXvector",x2,y1,x3-x2,y2-y1,{});
					}
					
					if(inter.view_graph.value != undefined){
						add_layer("ViewGraph",x2,y1,x3-x2,y2-y1,{});
					}
				}
			}
		}
		else{
			add_layer("Main",x2,y1,x3-x2,y2-y1,{});
			
			if(show_model == true){
				let claa = model.get_cla(); if(claa) model.ensure_lng(claa.camera,x3-x2);
				add_layer("AnnotationMap",x2,y1,x3-x2,y2-y1,{});
				add_layer("Annotation",x2,y1,x3-x2,y2-y1,{});
				if(claa && claa.camera.coord == "latlng"){
					add_layer("PointLabel",x2,y1,x3-x2,y2-y1,{});
				}
				add_layer("Compartment",x2,y1,x3-x2,y2-y1,{});
				add_layer("Transition",x2,y1,x3-x2,y2-y1,{});
				if(inter.comp_select.sbox && inter.comp_select.list.length > 1){
					add_layer("CompSelect",x2,y1,x3-x2,y2-y1,{});
					add_layer("CompSelectButton",x2,y1,x3-x2,y2-y1,{});
				}
			}
		
			if(inter.mode.type == "Add_Box"){
				add_layer("Select",x2,y1,x3-x2,y2-y1,{});
			}
			
			switch(inter.mode.type){
			case "Add_Compartment":
				{
					let w, h;
					let scale = model.get_scale()*Math.exp(model.get_cam().slider.value);
					let coord = model.get_coord();
					let ruler = model.get_ruler();
					
					switch(coord){
					case "cartesian": w = 4*grid*scale+marnew; h = compartment_height*scale+marnew; break;
					case "latlng": w = 2*latlng_radius*scale*ruler+marnew; if(w < 0.4) w = 0.4; h = w; break;
					default: error("Option not recognised 67"); break;
					}
					
					add_layer("AddCompartment",1000,10,w,h,{coord:coord});
				}
				break;
			
			case "Add_Label":
				{
					let mo = inter.mode;
					mo.si = si_anno*(mo.size/size_annotation_default)*model.get_scale()*model.get_ruler();
					mo.fo = get_font(mo.si);	
					mo.w = text_width(mo.te,mo.fo)+1;
					mo.h = mo.si;
				
					add_layer("AddLabel",1000,10,mo.w,mo.h,{});
				}
				break;
			}
			
			if(show_model == true){
				add_layer("LowerMenu",x2,y2-2.4,x3-x2,2.4,{});
				add_layer("UpperMenu",x2+1.2,y1,x3-x2-7,2,{});
			}
			
			if(model.show_warning() == "button"){
				let fr = 0.41;
				let dx = x3-x2;
				add_layer("ViewWarning",x2+fr*dx,y1,(1-2*fr)*dx,1.4,{});
			}
		}
	}
	
	let showbubble = false;
	
	let right_menu = "";
	let right_mid;
	
	let tree = inter.page_name.split("->");
	switch(tree[0]){
	case "Simulation": case "Inference": case "Post. Simulation":
		switch(tree[1]){
		//case "Generate Data":
			//if(edit_source.table_loaded != true) right_menu = tree[1];
			//break;
			
		case "Results": 
			switch(tree[2]){
			case "Populations": case "Transitions": case "Individuals": case "Derived":
			case "Parameters": case "Generations": case "Diagnostics": 
				right_menu = tree[2];
			
				let rpf = get_inf_res().plot_filter;
				
				switch(tree[2]){
				case "Diagnostics":
					{
						let p = model.get_p();
						let rpf2 = rpf.species[p];
						
						switch(rpf2.sel_diag_view.te){
						case "Trans. (dist.)": right_mid = "with key"; break;
						}
					}
					break;
					
				case "Parameters": 
					if(rpf.sel_paramview){
						switch(rpf.sel_paramview.te){
						case "Scatter": right_mid = "split"; break;
						case "Correlation": right_mid = "with key"; break;
						default:
							if(rpf.sel_paramviewtype){
								let pl = rpf.sel_paramviewtype.te;
								if(pl == "Trace" || pl =="Samples" || pl == "Distribution" || pl == "Graph (split)" || pl == "Histogram"){
									right_mid = "with key";
								}
							}
							break;
						}
					}
					break;
					
				case "Generations":
					if(rpf.sel_genview){
						right_mid = "with key";
					}
					break;
				
				case "Individuals":
					if(rpf.sel_indview.te == "Ind. Eff."){
						switch(rpf.sel_indeffview.te){
						case "Scatter": right_mid = "key only"; break;
						default: right_mid = "no key"; break;
						}
					}
					break;
				}
				break;
			}
			break;
		}
		break;
		
	case "Sim. Study":
		right_menu = "with key";
		break;
		
	case "Figures":
		right_menu = "with key";
		break;
	}
	
	if(inter.view_graph.value != undefined) right_menu = "GraphView";

	if(right_menu != "" && !loading){	
		let bot = y2; if(inter.corner_but) bot -= 3;
		
		let xr = x3-right_menu_width;
		let yr = y1 + right_menu_top;
	
		add_layer("RightMenuSlider",xr-right_menu_slider,yr,right_menu_slider,bot-yr-1,{});
		
		let l = inter.layer.length;
		
		add_layer("RightMenu",xr,yr,x3-xr,bot-yr,{type:right_menu});
		
		let box = get_but_box(inter.layer[l].but);
		
		let ymax = box.ymax; if(ymax == -LARGE) ymax = 0; 
		
		let yr2 = yr+ymax+3;	
	
		if(right_mid){
			let hh = bot-yr2-0.5;
			switch(right_mid){
			case "key only":
				add_layer("RightBotMenu",xr,yr2,x3-xr-0.5,hh,{});
				break;
				
			case "no key":
				add_layer("RightMidMenu",xr,yr2,x3-xr-0.5,hh,{});
				break;
				
			case "with key":
				add_layer("RightMidMenu",xr,yr2,x3-xr-0.5,0.63*hh,{});
				
				add_layer("RightBotMenu",xr,yr2+0.65*hh,x3-xr-0.5,0.32*hh,{});
				break;
				
			case "split":
				if(inter.loading_symbol.on != true){
					let lay = get_lay("Main");
					if(lay){
						let si = 0.8;
					
						let h1 = yr2+0.01*hh;
						lay.add_button({te:"X-AXIS", x:xr-lay.x+2.5, y:h1-1.4, dx:3, dy:0.8, si:si, font:get_font(si,"bold"), type:"Text", back_col:WHITE, col:BLACK});
						add_layer("RightMidMenu",xr,h1,x3-xr-0.5,0.43*hh,{});
						
						let h2 = yr2+0.55*hh;
						lay.add_button({te:"Y-AXIS", x:xr-lay.x+2.5, y:h2-1.4, dx:3, dy:0.8, si:si, font:get_font(si,"bold"), type:"Text", back_col:WHITE, col:BLACK});
						add_layer("RightBotMenu",xr,h2,x3-xr-0.5,0.43*hh,{});
					}
				}
				break;
			}
		}
		else{
			let dy = bot-yr2-0.5;
			add_layer("RightBotMenu",xr,yr2,x3-xr-0.5,dy,{});
		}
	}

	if(get_report() && inter.get_image.mask){
		add_layer("Mask",x2,y1,x3-x2,y2-y1,{});
	}

	add_layer("Frame",0,0,lay.dx,lay.dy,{x:x2, y:y1, dx:x3-x2, dy:y2-y1});

	add_layer("Menu",x1,yb,x2-x1,y2-yb,{});

	if(loading){
		let six = 4.7, siy = 3.7;
		add_layer("LoadingSymbol",(x2+x3)/2-six/2,(y1+y2)/2-siy/2,six,siy+8,{});
		
		add_layer("Logo",x1,ya,x2-x1,yb-ya,{});
	}
	else{
		if(inter.bubble.i != undefined && showbubble == false){
			add_layer("BubbleBack",x2,y1,x3-x2,y2-y1,{});
			add_layer("Bubble",10,10,10,10,{});
		}
		
		add_layer("Logo",x1,ya,x2-x1,yb-ya,{});

		if(inter.equation.te != undefined){
			add_layer("EquationBackground",0,0,lay.dx,lay.dy,{});
			let wid = 0.74*(x3-x1);
			
			add_layer("Equation",lay.dx/2-wid/2+menu_width/2,0,wid,lay.dy,{});
		}
		
		add_dropdown_select();
		
		if(inter.help.title != undefined){
			add_layer("HelpBackground",0,0,lay.dx,lay.dy,{});
			let wid = 0.6*(x3-x1); 
			if(inter.help.scroll_to_line != undefined) wid = 0.8*(x3-x1);
			add_layer("Help",lay.dx/2-wid/2+menu_width/2,0,wid,lay.dy,{});
		}
	}
	
	if(make_fig) add_layer("Figure",0,0,lay.dx,lay.dy,{});
} 


/// Determines if loading symbol
function loading_sym()
{
	if(inter.loading_symbol.on == true && inter.printing == false) return true;
	return false;
}


/// Places the selected dropdown layer on top of all the others
function add_dropdown_select()
{
	let source = inter.dropdown.source;
	let style = inter.dropdown.style;

	if(source != undefined){
		for(let l = 0; l < inter.layer.length; l++){
			let lay = inter.layer[l];
		
			if(lay.name == "Dropdown" && lay.op.source == source){
				let pos = lay.op.pos;

				let nl = pos.length;
				let nlmax = Math.floor((dropdown_dymax-dropdown_height)/dropdown_opheight);
				if(nlmax < 2) nlmax = 2;
				if(nl > nlmax) nl = nlmax;
		
				let dy = dropdown_height+dropdown_opheight*nl+0.7;
				dy = nearest_pixel(dy);
				
				if(lay.y+dy > page_char_hei -1){
					add_layer("Dropdown",lay.x,lay.y-dy+dropdown_height,lay.dx,dy,{source:source, pos:pos, direction:"Up", style:style});
					add_layer("DropdownOptions",lay.x+0.3,lay.y-dy+dropdown_height+0.3,lay.dx-0.6,dropdown_opheight*nlmax,{source:source, pos:pos});
				}
				else{
					add_layer("Dropdown",lay.x,lay.y,lay.dx,dy,{source:source, pos:pos, style:style});
					add_layer("DropdownOptions",lay.x+0.3,lay.y+dropdown_height+0.3,lay.dx-0.6,dropdown_opheight*nlmax,{source:source, pos:pos});
				}
				return;
			}
		}
		
		error("problem here");
	}
}


/// Starts the loading symbol
function start_loading_symbol(per,type)                                  
{
	if(get_report()) return;
	
	if(!inter.loading_symbol.on){
		let interval = setInterval(function(){ inter.loading_symbol.offset++; replot_loading_symbol();},110);
		inter.loading_symbol = {on:true, offset:0, interval:interval, percent:per, type:type};
	}
	else{
		inter.loading_symbol.percent = per;
		inter.loading_symbol.type = type;
	}
		
	switch(type){
	case "Start": case "StartPPC": case "StartEXT": case "Creating": loading_symbol_message("Creating..."); break;
	case "Spawn": loading_symbol_message("Initialising..."); break;
	case "Load File": case "Load Example": loading_symbol_message("Loading..."); break;
	case "mp4": loading_symbol_message("Create mp4..."); break;
	case "Gen": loading_symbol_message("Generating..."); break;
	}
}


/// Sets a message to the loading symbol
function loading_symbol_message(te)
{
	inter.loading_symbol.message = te;
}	


/// Sets the loading percentage
function set_loading_percent(per)
{
	inter.loading_symbol.percent = Math.floor(per);
	//prr(inter.loading_symbol.message+" "+inter.loading_symbol.percent+" per");
}


/// Stops the loading symbol
function stop_loading_symbol()                                   
{
	if(inter.loading_symbol.on){
		clearInterval(inter.loading_symbol.interval);
		inter.loading_symbol = {};
	}
}


/// Plots all the buttons on the current page
function plot_screen()                                    
{
	cv = inter.canvas_cv;

	clear_rectangle(0,0,inter.canw,inter.canh);   
	
	if(make_fig){
		cv.beginPath();
		cv.rect(0,0,inter.canw,inter.canh);
		cv.fillStyle = BLACK;
		cv.fill();
	}
	
	for(let i = 0; i < inter.layer.length; i++){
		let lay = inter.layer[i];
	
		if(lay.invisible != true && lay.can && lay.can.width > 0 && lay.can.height > 0){
			cv = inter.canvas_cv;

			if(lay.outline){	
				let out = lay.outline;
				if(out.style == "round"){
					let marx = out.marx, mary = out.mary;

					let extend = 0;
					if(lay.name == "Input" && lay.op.source.eqn == true) extend = expand_dx+0.2; 
					draw_round_rectangle(lay.x-marx,lay.y-mary,lay.dx+2*marx+extend,lay.dy+2*mary,0.5,WHITE,out.col);  
				}
				else{
					draw_rectangle(lay.x,lay.y,lay.dx,lay.dy,out.col,out.line);
				}
			}
		
			if(mask_plot(lay) == false){
				cv.drawImage(lay.can,Math.round(lay.x*inter.sca),Math.round(lay.y*inter.sca));
			}
		}
	}
	
	if(inter.loading_symbol.on) replot_loading_symbol();
	
	if(inter.bubble.out_of_range == true){	
		close_bubble();
		generate_screen();
		return;  
	}
}


/// Used to draw a map mask for density plots
function mask_plot(lay)
{
	if(lay.name == "GraphCompartments" && inter.graph.type == "Density"){
		let lay_mask = get_lay("GraphAnnotations");
		if(lay_mask && lay_mask.can){
			let can_mask = document.createElement('canvas');
			can_mask.width = lay.can.width;
			can_mask.height = lay.can.height;
			let cv_mask = can_mask.getContext('2d');
		
			cv_mask.drawImage(lay_mask.can,0,0);
			cv_mask.globalCompositeOperation = "source-in";
			cv_mask.drawImage(lay.can,0,0);
			
			cv.drawImage(can_mask,Math.round(lay_mask.x*inter.sca),Math.round(lay_mask.y*inter.sca));
			return true;
		}
	}
	return false;
}


/// Determines if a layer exist
function lay_exist(te)
{
	if(find(inter.layer,"name",te) == undefined) return false;
	return true;
}


/// Returns a layer based on the layer name
function get_lay(te)
{
	for(let l = 0; l < inter.layer.length; l++){
		if(inter.layer[l].name == te) return inter.layer[l];
	}
	
	print_layer();
	error("Cannot find layer3 "+te);
}


/// Finds a bounding box around all the button on a layer
function get_but_box(but)
{
	let xmin = LARGE, xmax = -LARGE;
	let ymin = LARGE, ymax = -LARGE;
	
	for(let i = 0; i < but.length; i++){
		let bu = but[i];
		if(bu.x < xmin) xmin = bu.x; if(bu.x+bu.dx > xmax) xmax = bu.x+bu.dx; 
		if(bu.y < ymin) ymin = bu.y; if(bu.y+bu.dy > ymax) ymax = bu.y+bu.dy; 
	}
	
	return {xmin:xmin, xmax:xmax, ymin:ymin, ymax:ymax};
}


/// Stores all the information in text boxes when they are created (such that editing the box does not directly effect the contents) 
function reset_text_box()
{
	inter.textbox_store = [];
}


/// Constructs a unique reference for a text box 
function add_ref(source)
{
	let ref = source.type;
	if(source.val != undefined) ref += "_"+source.val;
	if(source.val2 != undefined) ref += "_"+source.val2;
	source.ref = ref;
}


/// Replots the loading symbol
function replot_loading_symbol()
{
	let l = find(inter.layer,"name","LoadingSymbol");
	if(l == undefined){
		if(inter.printing == false) error("Cannot replot loading symbol");
		return;
	}
	
	let lay = inter.layer[l];
	
	lay.plot_button(lay.but[0]);	
	cv = inter.canvas_cv;
	cv.drawImage(lay.can,Math.round(lay.x*inter.sca),Math.round(lay.y*inter.sca));
	
	lay.plot_button(lay.but[1]);	
	cv.drawImage(lay.can,Math.round(lay.x*inter.sca),Math.round(lay.y*inter.sca));	
}


/// Replots a given layer
function replot_layer(name,sh)
{
	inter.replotting = true;
	
	let lay = get_lay(name);
	if(lay == undefined) return;

	if(sh != undefined){
		let but = lay.but;

		let shx = sh.x, shy = sh.y;
		for(let k = 0; k < but.length; k++){
			let bu = but[k];
			switch(bu.type){
			case "Nothing": case "CenterText": case "ClassBack": break;
			default:
				bu.x += shx;
				bu.y += shy;
				break;
			}
		}
		
		if(name == "Transition" || name == "GraphTransitions"){
			for(let k = 0; k < but.length; k++){
				let bu = but[k];
				let points = bu.points;
				if(points){
					for(let j = 0; j < points.length; j++){
						let po = points[j];
						po.x += shx;
						po.y += shy;
					}						
				}
		
				if(bu.type == "Transition"){
					let center = bu.center;
					if(center){
						center.x += shx;
						center.y += shy;
					}
				}	
			}
		}
	}
	else lay.initialise_buttons();
	lay.plot_buttons();
}


/// Sets focus on 
function set_focus_first()
{
	let sto = inter.textbox_store;
	let num = 0; while(num < sto.length && sto[num].source.hidden == true) num++;
	if(num < sto.length) set_focus(num,"end");
}


/// Sets focus on a text box
function set_focus(num,i)
{
	if(i == undefined) i = 0;
	let sto = inter.textbox_store;
	if(sto.length == 0) return;
	
	if(sto.length <= num){ error("set focus problem"); return;}

	let ref = sto[num].ref;
	
	let l = 0;
	while(l < inter.layer.length && 
	   !((inter.layer[l].name == "Input" || inter.layer[l].name == "TextBox") && ref == inter.layer[l].op.source.ref)) l++;
	
	if(l == inter.layer.length){ error("Could not find layer"); return;}
	
	if(i == "end"){
		let te = inter.layer[l].get_text_from_source();
		i = te.length;
	}
	inter.cursor = {l:l, i:i, on:0, interval:undefined, click_pos:0, time:0};	
}
	

/// Resets textbox_store such that only those used are kept	
function reset_textbox_store()
{
	let st = inter.textbox_store;
	for(let i = 0; i < st.length; i++) st[i].used = false;
}


/// Purges those which have not been used
function purge_textbox_store()
{
	let st = inter.textbox_store;
	let i = 0; 
	while(i < st.length){
		if(st[i].used == false) st.splice(i,1);
		else i++;
	}
}

	
/// Copies the altered contents of text boxes to their source
function copy_back_to_source()
{
	let sto = inter.textbox_store;
	
	for(let i = 0; i < sto.length; i++){
		copy_back_to_source2(sto[i]);
	}
}


/// Copies information in the input textbox back to the source
function copy_back_to_source2(tbs)
{
	let so = tbs.source;
	let te = tbs.te;
	
	switch(so.type){
	case "equation": inter.equation.te = te; break;
	case "description": 
		if(!end_str(te,"\n")) te += endl;
		model.description.te = te; 
		break;
	case "compartment": inter.rename_compartment = te; break;
	case "add_species_name": inter.bubble.species_name = te; break;
	case "add_classification_name": inter.bubble.classification_name = te; break;
	case "prefix": inter.bubble.prefix = te; break;
	case "classification_name": inter.rename_classification = te; break;
	case "species_name": inter.rename_species = te; break;
	case "init_population": edit_source.cla[so.cl].comp_init_pop[so.c].pop = Number(te); break;
		
	case "init_per":
		{
			let cip = edit_source.cla[so.cl].comp_init_pop;
			cip[so.c].pop_per = Number(te);
		
			let sum = 0;
			for(let c = 0; c < cip.length-1; c++) sum += cip[c].pop_per
			if(sum > 100 && sum < 100+TINY) sum = 100;
			cip[cip.length-1].pop_per = 100-sum;
		}
		break;
		
	case "init_globpopulation": edit_source.glob_comp[so.c].pop = Number(te); break;
	case "element": edit_source.table.ele[so.r][so.c] = te;	break;
	
	case "element_param": 
		{
			let val = Number(te); if(isNaN(val)) val = te; 
			set_element(inter.edit_param.value,so.pindex,val);
		}
		break;
	
	case "define_eqn": 
		{
			let val = te; 
			let th = find(model.param,"name",inter.bubble.par_name);
			if(th == undefined) error("Cannot find th");
			model.change_param(th,"define_eqn",val);
		}
		break;
	
	case "define_element_eqn": 
		{
			let val = Number(te); if(isNaN(val)) val = te; 
			set_element(inter.edit_param.value,so.pindex,val);
		}
		break;
		
	case "reparam_eqn": 
		{
			let val = te; 
			let th = find(model.param,"name",inter.bubble.par_name);
			if(th == undefined) error("Cannot find th");
			model.change_param(th,"reparam_eqn",val);
		}
		break;
	
	case "reparam_element_eqn": 
		{
			let val = Number(te); if(isNaN(val)) val = te; 
			set_element(inter.edit_param.value,so.pindex,val);
		}
		break;
	case "element_param_const": case "element_weight_const": 
		{
			let val = Number(te);
			set_element(inter.edit_param.value,so.pindex,val);
		}
		break;
		
	case "element_param_const_sym": case "element_param_const_covar": case "element_param_const_cor":
		{
			let val = Number(te);
			set_element(inter.edit_param.value,so.pindex,val);
		
			let rev=[]; rev[0] = so.pindex[1]; rev[1] = so.pindex[0];
			if(rev[0] != rev[1]){
				set_element(inter.edit_param.value,rev,".");
			}
		}
		break;
	
	case "element_factor_const": 
		{
			let val;
			if(te == "*") val = te;
			else val = Number(te);
			set_element(inter.edit_param.value,so.pindex,val);
		}
		break;
		
	case "element_Amatrix": inter.edit_Amatrix.A_value[so.j][so.i] = Number(te); break;	
	case "element_Xvector": inter.edit_Xvector.X_value[so.i] = Number(te); break;	
	case "find": inter.bubble.find = te; break;
	case "burnin": inter.bubble.burnin = Number(te); break;
	case "replace": inter.bubble.replace = te; break;
	case "time_start": edit_source.spec.time_start = te; break;
	case "time_end": edit_source.spec.time_end = te; break;
	case "pos_result": edit_source.spec.pos_result = te; break;
	case "neg_result": edit_source.spec.neg_result = te; break;
	case "percent": edit_source.spec.percent = te; break;
	case "sd": edit_source.spec.sd = te; break;	
	case "p": edit_source.spec.p = te; break;

	case "trans_mean": case "trans_period": 
		{
			let claa = model.species[so.p].cla[so.cl];
			update(claa.tra[so.i].value.mean_eqn,te);
			model.find_trans_pline(claa,so.i);
		}
		break;
		
	case "trans_rate":
		{
			let claa = model.species[so.p].cla[so.cl];
			update(claa.tra[so.i].value.rate_eqn,te);
			model.find_trans_pline(claa,so.i);
		}
		break;			
		
	case "trans_shape": 
		{
			let claa = model.species[so.p].cla[so.cl];
			update(claa.tra[so.i].value.shape_eqn,te); 
			model.find_trans_pline(claa,so.i);
		}
		break;	
		
	case "trans_scale": 
		{
			let claa = model.species[so.p].cla[so.cl];
			update(claa.tra[so.i].value.scale_eqn,te);
			model.find_trans_pline(claa,so.i);
		}
		break;
		
	case "trans_cv": 
		{
			let claa = model.species[so.p].cla[so.cl];
			update(claa.tra[so.i].value.cv_eqn,te); 
			model.find_trans_pline(claa,so.i);
		}
		break;
		
	case "trans_bp": 
		{
			let claa = model.species[so.p].cla[so.cl];
			update(claa.tra[so.i].value.bp_eqn,te); 
			model.find_trans_pline(claa,so.i);
		}
		break;

	case "trans_shape_erlang":
		{
			let claa = model.species[so.p].cla[so.cl];
			update(claa.tra[so.i].value.shape_erlang,te); 
			model.find_trans_pline(claa,so.i);
		}
		break;

	case "Se": update(edit_source.spec.Se_eqn,te); break;
	case "Sp": update(edit_source.spec.Sp_eqn,te); break;
	case "time_gap": edit_source.spec.time_gap = te; break;
	case "mut_rate": update(edit_source.spec.mut_rate_eqn,te); break;
	case "seq_var": update(edit_source.spec.seq_var_eqn,te); break;
	case "snp_root": edit_source.spec.snp_root = te; break;
	case "num_basep": edit_source.numbp = Number(te); break;
	case "frac_obs_eqn": update(edit_source.frac_obs_eqn,te); break;
	case "param_val":	
		{
			let par = model.param[so.val];
			par.value = te; 
			par.set = true;
			update_param(); 
		}
		break; 
	case "param_prior_const":
		{
			let par = model.param[so.val];
			par.prior_const = te;
			par.prior_const_set = true;
			update_param(); 
		}
		break; 
	case "label": inter.bubble.label.te = te; break;
	case "label_size": inter.bubble.label.size = te; break;
	case "label_anno": model.species[so.p].cla[so.cl].annotation[so.i].te = te; break;
	case "label_anno_size": model.species[so.p].cla[so.cl].annotation[so.i].size = te; break;
	case "prior_min": case "prior_min_covar": case "prior_dist_min": 
		inter.bubble.prior.value.min_eqn.te = te; 
		break;
	case "prior_max": case "prior_max_covar": case "prior_dist_max": 
		inter.bubble.prior.value.max_eqn.te = te; 
		break;
	case "prior_eta": case "prior_dist_eta": 
		inter.bubble.prior.value.eta_eqn.te = te; 
		break;
	case "prior_S": 
		inter.bubble.prior.value.S_eqn.te = te; 
		break;
	case "prior_nu": 
		inter.bubble.prior.value.nu_eqn.te = te; 
		break;
	case "prior_power": case "prior_dist_power": 
		inter.bubble.prior.value.power_eqn.te = te; 
		break;
	case "prior_mean": case "prior_dist_mean": 
		inter.bubble.prior.value.mean_eqn.te = te; 
		break;
	case "prior_shape": case "prior_dist_shape": 
		inter.bubble.prior.value.shape_eqn.te = te; 
		break;
	case "prior_sd": case "prior_dist_sd": case "prior_sd_covar":
		inter.bubble.prior.value.sd_eqn.te = te; 
		break;
	case "prior_cv": case "prior_dist_cv": 
		inter.bubble.prior.value.cv_eqn.te = te; 
		break;
	case "prior_alpha": case "prior_dist_alpha":
		inter.bubble.prior.value.alpha_eqn.te = te; 
		break;
	case "prior_beta": case "prior_dist_beta":
		inter.bubble.prior.value.beta_eqn.te = te; 
		break;
	case "prior_sigma": 
		inter.bubble.prior.value.sigma_eqn.te = te;
		break;

	case "derive_eqn1": inter.bubble.derived.eqn1.te = te; break;
	case "derive_eqn2": inter.bubble.derived.eqn2.te = te; break;
	case "derive_eqn": 
		update(model.derive[so.val].eqn2,te); 
		update_param();
		break;
	case "deriveparam_eqn": 
		update(model.derive[so.val].eqn1,te); 
		update_param();
		break;
	case "sim_t_start": model.sim_details.t_start = te; break;
	case "sim_t_end": model.sim_details.t_end = te; break;
	case "sim_number": model.sim_details.number = te; break;
	case "sim_timestep": model.sim_details.timestep = te; break;
	case "sim_indmax": model.sim_details.indmax = te; break;
	case "sim_paramout": model.sim_details.param_output_max = te; break;
	case "sim_seed": model.sim_details.seed = te; break;
	case "ppc_t_start": model.ppc_details.ppc_t_start = te; break;
	case "ppc_t_end": model.ppc_details.ppc_t_end = te; break;
	case "ppc_number": model.ppc_details.number = te; break;
	case "ppc_seed": model.ppc_details.seed = te; break;
	case "ppc_indmax": model.ppc_details.indmax = te; break;	
	case "ppc_paramout": model.ppc_details.param_output_max = te; break;
	case "inf_t_start": model.inf_details.t_start = te; break;
	case "inf_t_end": model.inf_details.t_end = te; break;
	case "inf_timestep": model.inf_details.timestep = te; break;
	case "inf_sample": model.inf_details.sample = te; break;
	case "inf_extend": inter.inf_extend = te; break;
	case "inf_seed": model.inf_details.seed = te; break;
	case "inf_abcsample": model.inf_details.abcsample = te; break;
	case "inf_output_param ": model.inf_details.output_param  = te; break;
	case "inf_outputstate": model.inf_details.output_state = te; break;
	case "inf_accfrac": model.inf_details.accfrac = te; break;
	case "inf_accfracsmc": model.inf_details.accfracsmc = te; break;
	case "inf_numgen": model.inf_details.numgen = te; break;
	case "inf_kernelsize": model.inf_details.kernelsize = te; break;
	case "inf_indmax": model.inf_details.indmax = te; break;
	case "inf_chain": model.inf_details.nchain = te; break;
	case "inf_npart": model.inf_details.npart = te; break;
	case "inf_gen_update": model.inf_details.gen_update = te; break;
	case "inf_cha_per_core": model.inf_details.cha_per_core = te; break;
	case "inf_part_per_core": model.inf_details.part_per_core = te; break;
	case "chain_nsiminit": model.inf_details.chain_nsiminit = te; break;
	case "anneal_rate": model.inf_details.anneal_rate = te; break;
	case "anneal_power": model.inf_details.anneal_power = te; break;
	case "burnin_frac": model.inf_details.burnin_frac = te; break;
	case "inf_paramout": model.inf_details.param_output_max = te; break;
	case "knot_times": inter.bubble.knot_times = te; break;
	case "knot_t_start": inter.bubble.knot_t_start = te; break;
	case "knot_t_end": inter.bubble.knot_t_end = te; break;
	case "knot_dt": inter.bubble.knot_dt = te; break;
	case "smooth_value": model.param[so.i].spline.smooth.value = te; break; 
	case "min": inter.bubble.min = Number(te); break;
	case "max": inter.bubble.max = Number(te); break;
	case "fixed_time": inter.bubble.fixed_time = Number(te); break;
	case "const_column": inter.bubble.const_column = te; break;
	case "time_gen": edit_source.time_gen = te; break;
	case "time_gen2": edit_source.time_gen2 = te; break;
	case "time_step": edit_source.time_step = te; break;
	case "alpha_val": inter.bubble.alpha_val = te; break;
	case "BF_val": inter.bubble.BF_val = te; break;
	case "fps": inter.fps = te; break;
	case "group_name": edit_source.name = te; break;
	case "slice_time": inter.bubble.slice_time = te; break;
	case "suffix": inter.bubble.suffix = te; break;
	case "dataname": inter.bubble.dataso.name = te; break;
	case "iegrname": inter.bubble.source.name = te; break;
	case "wild_card": inter.bubble.wildcard = te; break;
	case "comp_acc": edit_source.comp_acc = te; break;
	case "thresh": inter.bubble.dynamic_info.thresh.te = te; break;
	case "threshmin": inter.bubble.dynamic_info.threshmin.te = te; break;
	case "threshmax": inter.bubble.dynamic_info.threshmax.te = te; break;
	case "dist": inter.bubble.dynamic_info.dist = te; break;
	case "dynamic_weight": inter.bubble.dynamic_info.weight_eqn.te = te; break;
	case "dynamic_eqn": inter.bubble.dynamic_info.eqn.te = te; break;
	default: error("SOURCE PROBLEM: "+so.type); break;
	}
}


/// Checks that a string is a number
function check_number(te)
{
	let num = Number(te);
	if(isNaN(num)) return "Must be a number";
	return "";
}
		
		
/// Checks that a string is a non-negative number
function check_nonnegative(te)
{
	let num = Number(te);
	if(isNaN(num)) return "Must be a number";
	else{
		if(num < 0) return "Must be non-negative";
	}
	return "";
}


/// Checks that a string is a positive number
function check_posnumber(te)
{
	let num = Number(te);
	if(isNaN(num)) return "Must be a number";
	else{
		if(num <= 0) return "Must be positive";
	}
	return "";
}


/// Checks formatting for times
function check_times(te)
{
	let spl = te.split(",");
	for(let i = 0; i < spl.length; i++){
		let st = spl[i];
		if(isNaN(st)){
			if(spl.length == 1) return "Must be a number";
			else return "'"+st+"' must be a number";
		}
	}
	return "";
}


/// Checks that a string is a number between zero and one
function check_zeroone(te)
{
	let num = Number(te);
	if(isNaN(num)) return "Must be a number";
	else{
		if(num < 0 || num > 1) return "Must be between 0 and 1, inclusive";
	}
	return "";
}


/// Checks that a string is a number between zero and one exclussive
function check_zeroone_excl(te)
{
	let num = Number(te);
	if(isNaN(num)) return "Must be a number";
	else{
		if(num <= 0 || num >= 1) return "Must be between 0 and 1, exclusive";
	}
	return "";
}


/// Checks that a string is a percentage
function check_percent(te)
{
	let num = Number(te);
	if(isNaN(num)) return "Must be a number";
	else{
		if(num <= 0) return "Number be positive";
		if(num > 100) return "Cannot be greater than 100%";
	}
	return "";
}


/// Checks that a string is a non-negative integer
function check_integer(te)
{
	let num = Number(te);
	if(isNaN(num) || num < 0 || num != Math.floor(num)){
		return "Must be an integer";
	}
	return "";
}


/// Checks that a string is a positive integer
function check_posinteger(te)
{
	let num = Number(te);
	if(isNaN(num) || num <= 0 || num != Math.floor(num)){
		return "Must be a positive integer";
	}
	return "";
}


/// Checks for any error in text boxes
function check_error_textbox()
{
	let sto = inter.textbox_store;
	
	for(let i = 0; i < sto.length; i++){
		if(check_error_textbox2(sto[i]) == true) return true;
	}
	return false;
}
	
	
/// Checks for error in the text box
function check_error_textbox2(tbs)
{
	let warn = "";
	
	let bub = inter.bubble;
	
	let source = tbs.source;

	if(source.hidden != true){
		let te = tbs.te;
		
		if(te == "") warn = "Cannot be empty!";
		
		let char_lim = 20;

		if(warn == ""){	
			let type = source.type;

			switch(type){ 			
			case "compartment":
				{
					let warn_comp = model.check_comp_name(te);
					if(warn_comp != undefined) warn = warn_comp;
					else{
						let list = model.find_clones(source.p,source.cl);	
						let pos = [];
						pos.push({p:source.p, cl:source.cl, c:source.i});
						for(let k = 0; k < list.length; k++){
							let li = list[k];
							pos.push({p:li.p, cl:li.cl, c:source.i});
						}
					
						let warn_name = model.check_name(te,pos);
						if(warn_name != undefined) warn = warn_name;		
					}
					char_lim = name_ch_max;
				}
				break;
				
			case "add_classification_name":
				{
					let warn_name = model.check_name(te,[]);
					if(warn_name != undefined) warn = warn_name;		
					char_lim = name_ch_max;
				}
				break;
				
			case "prefix":
				break;
				
			case "classification_name":
				{
					let list = model.find_clones(source.p,source.cl);	
					list.push({p:source.p,cl:source.cl});
			
					let warn_name = model.check_name(te,list);
					if(warn_name != undefined) warn = warn_name;				
					char_lim = name_ch_max;
				}
				break;
				
			case "species_name":
				{
					let warn_name = model.check_name(te,[{p:tbs.source.p}]);
					if(warn_name != undefined) warn = warn_name;		
					char_lim = name_ch_max;
				}
				break;
				
				
			case "add_species_name":
				{
					let warn_name = model.check_name(te,[]);
					if(warn_name != undefined) warn = warn_name;		
					char_lim = name_ch_max;
				}
				break;
			
			case "init_population": case "init_per": case "init_globpopulation":
				{
					warn = check_nonnegative(te);
				
					if(warn == "" && source.type == "init_per"){
						let cip = edit_source.cla[source.cl].comp_init_pop
						let sum = 0;
						for(let c = 0; c < cip.length-1; c++){
							sum += cip[c].pop_per;
						}
						if(sum > 100+TINY) warn = "This is too large";
					}
				}
				break;
				
			case "element":
				char_lim = LARGE; 
				warn = check_element(te,source.c,edit_source);
				break;
			
			case "find":
				break;
			
			case "replace":
				break;

			case "time_start": case "time_end":
				{
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
				}
				break;
				
			case "sim_t_start": case "sim_t_end": case "inf_t_start":
			case "inf_t_end": case "ppc_t_start": case "ppc_t_end":
				warn = check_number(te);
				break;
				
			case "sim_timestep": case "inf_timestep": 
				warn = check_posnumber(te);
				break;

			case "inf_sample": case "inf_abcsample": 
				warn = check_posinteger(te);
				if(warn == "" && Number(te) < 100 && testing == false) warn = "Must be 100 or more";
				break;
				
			case "inf_extend":
				{
					let spl = te.split("%");
					warn = check_posinteger(spl[0]);
					
					let num = Number(spl[0]);
					if(!isNaN(num)){
						if(spl.length == 1){
							let rpf = get_inf_res().plot_filter;
							if(num <= rpf.details.sample){
								warn = "Must be greater than "+rpf.details.sample;
							}
						}
						else{
							if(num <= 100) warn = "Must be greater than 100%";
						}
					}
				}					
				break;
			
			case "inf_chain":
				warn = check_posinteger(te);
				//if(warn == "" && Number(te) > 10) warn = "Cannot be greater than 10";
				break;
				
			case "inf_npart":
				{
					let num = Number(te);
					if(isNaN(num) || num <= 1 || num != Math.floor(num)){
						warn = "Must be ≥ 2";
					}
				}
				break;
				
			case "inf_gen_update":
				warn = check_percent(te);
				break;
				
			case "inf_cha_per_core": case "inf_part_per_core":
				warn = check_posinteger(te);
				break;
			
			case "inf_output_param ": 
				warn = check_posinteger(te);
				break;
			
			case "inf_outputstate":
				warn = check_posinteger(te);
				break;
				
			case "inf_accfrac": case "inf_accfracsmc": 
				warn = check_zeroone(te)
				break;
		
			case "inf_numgen":
				warn = check_posinteger(te);
				break;
				
			case "inf_kernelsize":
				warn = check_posnumber(te);
				break;
			
			case "sim_indmax": case "inf_indmax": case "ppc_indmax":
				warn = check_posinteger(te);
				break;
				
			case "chain_nsiminit":
				warn = check_posinteger(te);
				break;
				
			case "anneal_rate":
				warn = check_posnumber(te);
				break;
			
			case "anneal_power":
				warn = check_posnumber(te);
				break;
				
			case "burnin_frac":
				{
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
					else{
						if(num < 1 || num > 90) warn = "Must be in range 1-90";
					}
				}
				break;
				
			case "sim_paramout": case "inf_paramout": case "ppc_paramout":
				warn = check_posinteger(te);
				break;
				
			case "sim_seed": case "inf_seed": case "ppc_seed":
				warn = check_integer(te);
				if(warn == ""){ if(Number(te) > seed_max) warn = "Between 0-"+seed_max;}
				break;
				
			case "Se": case "Sp":
				if(!isNaN(te)) warn = check_zeroone(te);
				break;
			
			case "time_gap":
				warn = check_posinteger(te);
				break;
			
			case "mut_rate": case "seq_var":
				if(!isNaN(te)) warn = check_zeroone(te);
				break;
			
			case "snp_root": 
				break;
				
			case "num_basep":
				warn = check_posinteger(te);
				break;
			
			case "frac_obs_eqn":
				if(!isNaN(te)){
					warn = check_zeroone(te);
				}
				break;
			
			case "pos_result": case "neg_result":
				break;
				
			case "percent": 
				warn = check_percent(te);
				break;
				
			case "sd":
				warn = check_posnumber(te);
				break;
				
			case "p": 
				warn = check_zeroone_excl(te);
				break;
				
			case "label_anno": case "label":
				char_lim = 100; 
				break;
			
			case "param_val":
				warn = check_number(te);
				break;
				
			case "param_prior_const":
				warn = check_number(te);
				break;
			
			case "element_param":
				break;

			case "define_eqn":
				{
					let th = find(model.param,"name",inter.bubble.par_name);
					if(th == undefined) error("Cannot find th");
					let res = define_reparam_eqn_check(te,th);
					if(res.err == true) warn = res.msg;
				}
				break;
			
			case "define_element_eqn":
				warn = define_reparam_element_check(te,true,inter.edit_param.time_dep);
				break;
			
			case "reparam_eqn": 
				{
					let th = find(model.param,"name",inter.bubble.par_name);
					if(th == undefined) error("Cannot find th");
					let res = define_reparam_eqn_check(te,th);
					if(res.err == true) warn = res.msg;
				}
				break;
				
			case "reparam_element_eqn":
				warn = define_reparam_element_check(te,false,inter.edit_param.time_dep);
				break;
				
			case "element_param_const": 
				{
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
				}
				break;
			
			case "element_param_const_sym": 
				{
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
				}
				break;
				
			case "element_param_const_covar":
				{
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
					if(num <= 0) warn = "Must be positive";
					if(num >= VAR_MAX) warn = "Must be less than "+VAR_MAX;
				}
				break;

			case "element_param_const_cor":
				{
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
					if(num <= -COR_MAX) warn = "Must be greater than -"+COR_MAX;
					if(num >= COR_MAX) warn = "Must be less than "+COR_MAX;
				}
				break;
				
			case "element_factor_const": 
				{
					if(te != "*"){
						let num = Number(te);
						if(isNaN(num)) warn = "Must be a number";
						if(num < 0) warn = "Must be non-negative";
					}
				}
				break;
				
			case "element_weight_const": 
				{
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
					if(num <= 0) warn = "Must be positive";
				}
				break;
				
			case "element_Amatrix":
				{	
					let num = Number(te);
					if(isNaN(num)) warn = "Must be a number";
				}
				break;
				
			case "trans_period":
				warn = check_posnumber(te);
				break;
				
			case "trans_rate":
			case "trans_mean":
			case "trans_shape":
			case "trans_bp":
			case "trans_cv":
				break;
			
			case "trans_shape_erlang": 
				warn = check_posinteger(te);
				break;
			
			case "prior_min": case "prior_max": case "prior_mean":
				switch(bub.prior.type.te){
				case "exp": case "gamma": case "log-normal": warn = check_posnumber(te); break;
				case "normal": warn = check_number(te); break;
				case "uniform": warn = check_number(te); break;
				case "inverse": warn = check_posnumber(te); break;
				case "power": warn = check_posnumber(te); break;
				case "covar-uniform-lkj": warn = check_posnumber(te); break;
				case "covar-jeffreys": warn = check_posnumber(te); break;
				case "covar-uniform": warn = check_posnumber(te); break;
				case "fix": warn = check_number(te); break;
				case "bernoulli": warn = check_zeroone(te); break;
				default: error("option problem"); break;
				}
				break;
			
			case "prior_min_covar":
				warn = check_posnumber(te);
				if(warn == ""){
					if(Number(te) < VAR_MIN) warn = "Cannot be less than "+VAR_MIN;
				}
				break;
				
			case "prior_max_covar": 
				warn = check_posnumber(te);
				if(warn == ""){
					if(Number(te) > VAR_MAX) warn = "Cannot be more than "+VAR_MAX;
				}
				break;
				
			case "prior_eta":
				warn = check_posnumber(te);
				if(!isNaN(te)){
					let num = Number(te);
					if(num < 1) warn = "Cannot be less than one."; 
					if(num > ETA_MAX) warn = "Cannot be greater than "+ETA_MAX+"."; 
				}
				break;
				
			case "prior_S":
				warn = check_posnumber(te);
				break;
				
			case "prior_nu":
				warn = check_posinteger(te);
				break;
				
			case "prior_power":
				warn = check_number(te);
				break;
				
			case "prior_alpha": warn = check_posnumber(te); break;

			case "prior_beta": warn = check_posnumber(te); break;
	
			case "prior_sigma": warn = check_posnumber(te); break;
				
			case "prior_shape": case "prior_sd": case "prior_cv": 
				warn = check_posnumber(te);
				break;
				
			case "prior_sd_covar":
				if(isNaN(te)) warn = "Not a number";
				else{
					let num = Number(te);
					if(num < SD_VAR_MIN) warn = "Cannot be less than "+SD_VAR_MIN;
					if(num > SD_VAR_MAX) warn = "Cannot be more than "+SD_VAR_MAX;
				}
				break;
				
			case "prior_dist_min": case "prior_dist_max":  // These all checked in equations later
			case "prior_dist_power": case "prior_dist_mean":
			case "prior_dist_shape": case "prior_dist_sd": case "prior_dist_cv": 
			case "prior_dist_alpha": case "prior_dist_beta":
			case "prior_dist_eta":		
				break;

			case "knot_times":
				warn = check_knot_times(te);
				char_lim = 100000;
				break;
				
			case "knot_t_start": case "knot_t_end":
				warn = check_number(te);
				break;
				
			case "knot_dt":
				warn = check_posnumber(te);
				break;
				
			case "smooth_value":
				warn = check_posnumber(te);
				break;
				
			case "derive_eqn":
				break;
			
			case "derive_eqn1": case "derive_eqn2": break;
			case "derive_eqn": case "deriveparam_eqn": break;
			
			case "dynamic_weight": break;
			case "dynamic_eqn": break;
			
			case "sim_number": case "ppc_number": 
				if(isNaN(te)) warn = "Must be a number";
				let num = Number(te);
				if(num <= 0 || num != Math.floor(num)) warn = "Must be a positive integer";
				break;
			
			case "min": case "max":
				if(isNaN(te)) warn = "Must be a number";
				break;
				
			case "fixed_time":
				if(isNaN(te)) warn = "Must be a number";
				break;
			
			case "const_column":
				break;
			
			case "element_Xvector":
				if(isNaN(te)) warn = "Must be a number";
				break;
				
			case "burnin": 
				if(isNaN(te)) warn = "Must be a number";
				else{
					let num = Number(te);
					if(num < 0 || num > 90)  warn = "Must be between 0% and 90%";
				}
				break;
			
			case "time_gen":
				if(isNaN(te)) warn = "Must be a number";
				if(Number(te) <= 0) warn = "Must be positive";
				break;
				
			case "time_gen2":
				warn = check_times(te);	
				break;
			
			case "comp_acc":
				warn = check_zeroone(te);
				break;
				
			case "thresh": case "threshmin": case "threshmax": 
				if(!isNaN(te)){
					warn = check_nonnegative(te);
				}
				break;
				
			case "dist":
				warn = check_nonnegative(te);
				break;
			
			case "time_step":
				warn = check_posnumber(te);	
				break;
			
			case "alpha_val":
				warn = check_posnumber(te);	
				break;
				
			case "BF_val":
				warn = check_number(te);	
				break;
				
			case "fps":
				warn = check_posinteger(te);	
				break;
				
			case "group_name":
				break;
				
			case "wild_card":
				break;
				
			case "slice_time":
				if(isNaN(te)) warn = "Must be a number";
				else{
					let details = bub.bu.rpf.details;
					let t_start = Number(details.t_start);
					let t_end = Number(details.t_end);	
					let t = Number(te);
					if(t < t_start || t > t_end) warn = "Not in time range";
				}	
				break;
				
			case "suffix":
				if(!model.allow_suffix(te)){
					warn = "Not valid";
				}
				break;
				
			case "dataname":
				char_lim = 100;
				break;
				
			case "iegrname":
				if(contains_space(te)) warn = "Cannot contain space";
				char_lim = 10;
				break;
				
			case "label_size": case "label_anno_size":
				warn = check_posinteger(te)
				break;
				
			case "":
				break;
				
			default:
				error("Option not recognised 80"+source.type); 
				break;
			}
		}
				
		if(source.eqn != true && te.length > char_lim && warn == ""){
			warn = "Not more than "+char_lim+" characters";
		}
		
		if(source.eqn == true && warn == ""){
			tbs.eqn.te = te;
			
			let eqn = copy(tbs.eqn);
		
			eqn.type = change_prior_type(eqn,source.type);
			set_mode_range(eqn);
	
			extract_equation_properties(eqn);
			
			add_gen_data_warn(eqn);
	
			if(eqn.warn.length > 0) warn = eqn.warn[0].te;
			else{
				if(source.type == "derive_eqn"){
					if(source.val != undefined){
						let eqn1 = model.derive[source.val].eqn1;
						if(eqn1 != undefined){
							let res = check_derived_param(eqn,eqn1);
							if(res.err == true) warn = res.msg;
						}
					}
				}
			}
		}
	}
	
	tbs.warning = warn;
	if(warn != "") return true;
	return false;
}


/// Specifies types for prior
function change_prior_type(eqn,stype)
{
	switch(stype){
	case "prior_dist_min": case "prior_dist_max": case "prior_dist_mean": 
		switch(inter.bubble.prior.type.te){
		case "exp": case "gamma": case "log-normal": 
		case "inverse": case "power": case "covar-uniform-lkj": case "covar-jeffreys": 
		case "covar-uniform": 
			return "pos";	
		
		case "mean":
			return "norm";	
		
		case "bernoulli": 
			return "zeroone";	
			
		default:
			return "norm";	
		}
		break;
			
	case "prior_dist_power": 
		return "norm";	
				
	case "prior_dist_shape": case "prior_dist_sd": case "prior_dist_cv": 
	case "prior_dist_alpha": case "prior_dist_beta":
		return "pos";		
	
	case "prior_dist_eta":
		return "etarange";
	}
	
	return eqn.type;
}


/// Gets font information for text box
function get_font_info()
{
	if(subtab_name() != "Description"){
		return { fsi: equation_fontsi, lh: equation_linesi, font: get_font(equation_fontsi,"","times")};
	}
	else{
		return { fsi: textbox_fontsi, lh: textbox_linesi, font: get_font(textbox_fontsi)};
	}
}
