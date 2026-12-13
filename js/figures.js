/// Adds figure buttons
function add_figures_buts(lay)
{
	let figs = inter.figures;
	
	let cx = corner.x;
	let cy = corner.y;
	
	let title;

	if(figs.fig.length == 0) title = "No figures";
	else title = figs.fig[figs.sel].name+" "+"("+(figs.sel+1)+" / "+figs.fig.length+")";
	
	cy = lay.add_title(title,cx,cy,{te:figure_text});
	
	lay.add_button({te:"Create figure", x:39, y:cy-2.2, dx:7, dy:1.5, ac:"NewFigure", type:"NewModel"});
	
	cy += 1;

	let x1 = lay.x+cx;
	let x2 = lay.x+lay.dx-cx;
	let y1 = lay.y+cy+0.5;
	let y2 = lay.y+lay.dy-1;
		
	let w = x2-x1 - right_menu_width+1;
	
	y2 -= 3;
	add_layer("Figures",x1,y1,w,y2-y1,{});
		
	lay.add_corner_button([["Export","Grey","ExportFigure"]],{x:lay.dx-button_margin.dx, y:lay.dy-button_margin.dy});
}


/// Gets the positions for all the sub figures
function get_figure_positions(i)
{
	let figs = inter.figures;
	let fig = figs.fig[i];
	
	let subfig = fig.subfig;
	let F = subfig.length;
		
	let ncol = Number(fig.ncol.te);
	let nrow = Math.floor((F+ncol-1)/ncol);
	
	let colw=[];
	for(let c = 0; c < ncol; c++) colw[c] = 0;
	
	let colh=[];
	for(let r = 0; r < nrow; r++) colh[r] = 0;
	
	for(let i = 0; i < F; i++){
		let pic = figs.pic[subfig[i].pic].im;
		
		let c = i%ncol;
		let r = Math.floor(i/ncol);
		
		let wid = pic.width;
		let hei = pic.height;
		
		if(wid > colw[c]) colw[c] = wid;
		if(hei > colh[r]) colh[r] = hei;
	}

	for(let c = 0; c < ncol; c++){
		if(colw[c] == 0) colw[c] = colw[0];
	}
	
	let tot = 0;
	for(let c = 0; c < ncol; c++){
		tot += colw[c];
	}
	
	let mar = Math.floor(0.03*tot/ncol);
			
	let colwsum=[];
	let wsum = 0;
	for(let c = 0; c < ncol; c++){
		wsum += mar;
		colwsum[c] = wsum;
		wsum += colw[c];
	}

	let colhsum=[];
	let hsum = 0;
	for(let r = 0; r < nrow; r++){
		colhsum[r] = hsum;
		hsum += colh[r];
	}

	return { colwsum:colwsum, colhsum:colhsum, wsum:wsum, hsum:hsum};
}


/// Adds a mask (so graph can't be seen when generating
function add_mask_content(lay)
{
	let get_im = inter.get_image;
	
	let te = "Generating... "+Math.floor(get_im.sf_index*100/(TINY+get_im.nsf-1))+"%";
	
	lay.add_button({te:te, x:0, y:0, dx:lay.dx, dy:lay.dy, type:"Mask"});
}
	

/// Adds in the content for figure
function add_figure_content(lay)
{
	let figs = inter.figures;
	if(figs.fig.length == 0) return;
	
	let fig_pos = get_figure_positions(figs.sel);
	
	let ww = lay.dx-1.5;
	let sc = ww/fig_pos.wsum;
	
	let ncol = fig_pos.colwsum.length;
	
	let ruler = ww/ncol;
	let si = get_font_si(ncol,ruler);

	let fo = get_font(si);
	
	let subfig = figs.fig[figs.sel].subfig;
	
	for(let i = 0; i < subfig.length; i++){
		let c = i%ncol;
		let r = Math.floor(i/ncol);
	
		let pic = figs.pic[subfig[i].pic].im;
		let wid = pic.width;
		let hei = pic.height;
		
		let x = fig_pos.colwsum[c]*sc;
		let y = fig_pos.colhsum[r]*sc;
		
		lay.add_button({te:"("+alphabet[i]+")", si:si, x_lab:figure_lab_x*ruler, y_lab:figure_lab_y*ruler, pic:pic, x:x, y:y, dx:wid*sc, dy:hei*sc, type:"FigureImage", ac:"SelFig", i:i});
	}
}


/// Gets the size of the font
function get_font_si(ncol,ruler)
{
	return 0.045*ruler*Math.pow((ncol/2),0.8);
}


/// Export the final figure
function export_figure(filename)
{
	let figs = inter.figures;
	let fig_pos = get_figure_positions(figs.sel);
	
	let outcan = document.createElement('canvas');
	outcan.width = fig_pos.wsum;
	outcan.height = fig_pos.hsum;
	
	let outcv = outcan.getContext('2d');
	
	let ncol = fig_pos.colwsum.length;
	
	let ruler = fig_pos.wsum/ncol;
	let si = get_font_si(ncol,ruler);

	let fo = Math.floor(si)+"px arial";
	
	let fig = figs.fig[figs.sel];
	for(let i = 0; i < fig.subfig.length; i++){
		
		let c = i%ncol;
		let r = Math.floor(i/ncol);
		
		let pic = figs.pic[fig.subfig[i].pic].im;
		let wid = pic.width;
		let hei = pic.height;
		
		let x = fig_pos.colwsum[c];
		let y = fig_pos.colhsum[r];
		
		outcv.drawImage(pic,x,y);
		
		outcv.font = fo;		
		outcv.textAlign = 'left';
		outcv.fillStyle = BLACK;
		outcv.fillText("("+alphabet[i]+")",x+Math.floor(figure_lab_x*ruler),y+Math.floor(figure_lab_y*ruler));
	}
	
	save_image(outcan,filename);
}


/// Export the final figure
function save_figures(filename)
{
	let figs = inter.figures;
	
	let te = "";
	te += "nfigures="+figs.fig.length + endl;
	for(i = 0; i < figs.fig.length; i++){
		let fig = figs.fig[i];
		te += "name="+fig.name+"|ncol="+fig.ncol.te+"|";
		
		let subfig = fig.subfig;
		te += "nsubfig="+subfig.length+"|";
		for(let j = 0; j < subfig.length; j++){
			let sf = subfig[j];
			te += "pic="+sf.pic+"|page="+sf.page+"|subpage="+sf.subpage+"|";	
		}
	
		te += endl;
	}
	
	te += "npics="+figs.pic.length + endl;
	for(let i = 0; i < figs.pic.length; i++){
		let pic = figs.pic[i];
		
		te += "image=";
		if(pic.im_st != undefined) te += pic.im_st;
		else te += pic.im.toDataURL();
		te += endl;
	}
		
	write_file_async(te,filename);
}


/// Gets the value prop=val 
function get_equal_val(prop,te)
{
	if(!begin_str(te,prop+"=")) return;
	return te.substr(prop.length+1);
}


/// Gets the value prop=val 
function get_equal_num(prop,te)
{
	if(!begin_str(te,prop+"=")) return;
	let num = Number(te.substr(prop.length+1));
	if(isNaN(num)) return;
	return Number(num);
}


/// Loads figures from a file
function load_figures(filename)
{
	const fs = require('fs');
	const data = fs.readFileSync(filename, { encoding: 'utf8'});

	let lines = data.split("\n");
	
	let figs = inter.figures;
	figs.fig = [];
	figs.pic = [];
	
	let nfigs = get_equal_num("nfigures",lines[0]); 
	if(nfigs == undefined) return false;
	
	for(let f = 0; f < nfigs; f++){
		let spl = lines[1+f].split("|");
		
		let name = get_equal_val("name",spl[0]);
		let ncol = get_equal_num("ncol",spl[1]);
		let fig = {name:name, ncol:{te:String(ncol)}, subfig:[]};
		
		let nsub = get_equal_num("nsubfig",spl[2]);
		if(nsub == undefined) return false;
		for(let i = 0; i < nsub; i++){
			let pic = get_equal_num("pic",spl[3+3*i]);
			if(pic == undefined) return false;
			let page = get_equal_val("page",spl[4+3*i]);
			let subpage = get_equal_val("page",spl[5+3*i]);
			fig.subfig[i] = { pic:pic, page:page, subpage:subpage};
		}
		figs.fig[f] = fig;
	}
	
	let npics = get_equal_num("npics",lines[1+nfigs]); 
	if(npics == undefined) return false;
	
	figs.num_loaded = 0;
	
	for(let i = 0; i < npics; i++){
		let im = get_equal_val("image",lines[2+nfigs+i]);
		
		let ima = new Image();
		ima.onload = function(i){
			figs.num_loaded++;
			if(figs.num_loaded == npics){
				setTimeout(function(){
					remove_pics_not_used();
					generate_screen();
				}, 10);
			}				
		}
		ima.src = im;
		 
		figs.pic[i] = { im:ima, im_st:im}
	}
	figs.sel = 0;
	
	initialise_pages();
	
	generate_screen();
	
	change_page({pa:"Figures"});
	
	return true;
}


/// Deletes a figure
function delete_figure(i)
{
	let figs = inter.figures;
	let sel = figs.sel;
	let subfig = figs.fig[sel].subfig;
			
	subfig.splice(i,1);
	if(subfig.length == 0){
		figs.fig.splice(sel);
		if(figs.sel == figs.fig.length){
			if(sel == 0){
				initialise_pages();
				change_page({pa:"Model",su:"Compartments"});
			}
			else{
				figs.sel--;
			}
		}
	}
	remove_pics_not_used();
}

	
/// Removes any pictures not used
function remove_pics_not_used()
{
	let figs = inter.figures;

	let pic_used=[];
	for(let i = 0; i < figs.pic.length; i++) pic_used[i] = false;
	
	for(let i = 0; i < figs.fig.length; i++){
		let fi = figs.fig[i];
		for(let j = 0; j < fi.subfig.length; j++){
			let sf = fi.subfig[j];
			pic_used[sf.pic] = true;
		}
	}
	
	let map=[];
	let pic_new=[];
	for(let i = 0; i < figs.pic.length; i++){
		if(pic_used[i] == true){
			map[i] = pic_new.length;
			pic_new.push(figs.pic[i]);
		}
	}
	
	if(pic_new.length != figs.pic.length){
		figs.pic = pic_new;
	
		for(let i = 0; i < figs.fig.length; i++){
			let fi = figs.fig[i];
			for(let j = 0; j < fi.subfig.length; j++){
				let sf = fi.subfig[j];
				sf.pic = map[sf.pic];
			}
		}
	}
}


/// Creates a new figure
function create_new_fig()
{
	let figs = inter.figures;
	
	let name;
	for(let loop = 1; loop < 1000; loop++){
		name = "Figure "+loop;
		if(find(figs.fig,"name",name) == undefined) break;
	}
	
	figs.sel = figs.fig.length;
	
	figs.fig.push({name:name, ncol:{te:"2"}, subfig:[]});
}


/// Inserts a new subfigure
function insert_subfig(page,subpage,pic)
{
	let figs = inter.figures;
	
	figs.fig[figs.sel].subfig.push({ page:page, subpage:subpage, pic:figs.pic.length});
			
	figs.pic.push({im:pic});
}


/// Reduces the number of sim study plot
function left_sim_study()
{
	inter.sim_study_num--;
	if(inter.sim_study_num < 0) inter.sim_study_num = model.sim_study_data.length-1;
	inter.graph.reset();
}
	
	
/// Increases the number of sim study plot
function right_sim_study()
{
	inter.sim_study_num++;
	if(inter.sim_study_num == model.sim_study_data.length) inter.sim_study_num = 0;
	inter.graph.reset();
}


/// Gets a red shade
function get_red_shade(f) 
{
	let ma = 240.0;	
	return "rgb("+ Math.floor(ma)+","+Math.floor(ma*(1-f))+","+Math.floor(ma*(1-f))+")";
}
	
	
/// Gets a blue shade
function get_blue_shade(f) 
{
	let ma = 240.0;	
	return "rgb("+Math.floor(ma*(1-f))+","+Math.floor(ma*(1-f))+","+Math.floor(ma)+")";
}


/// Adds the graphs from simulation study
function add_sim_study_buts(lay)
{
	let cx = corner.x;
	let cy = corner.y;

	let num = inter.sim_study_num;
	
	let gr = model.sim_study_data[num];
	let title = "";
	if(gr.sec_title != "") title += gr.sec_title+": ";
	if(gr.title != "") title += gr.title;
	else{
		if(gr.layer_sel != undefined) title += gr.layer_list[gr.layer_sel.value].name;
	}
	
	title += " ("+(num+1)+" / "+model.sim_study_data.length+")";
	
	let help = sim_study_text;
	if(gr.grid) help = sim_study_grid_text;
	
	cy = lay.add_title(title,cx,cy,{title:"Simualtion study plots",te:help});
	cy += 1;

	let key = [];
	
	if(inter.graph.init != true){
		let data=[];
		
		if(inter.sim_study_num >= model.sim_study_data.length){
			inter.sim_study_num = 0;
		}
		
		let gr = model.sim_study_data[inter.sim_study_num];
	
		let grid_on = false;
		let cut_on = false;
		let cut_name;
		
		if(gr.layer_sel != undefined){   // Grid plot
			let grid_value_true, grid_value_CImin, grid_value_CImax;
			
			let k = gr.layer_sel.value;
			switch(inter.scan_view.te){
			case "x-cut": case "y-cut": 
			case "x-cut select": case "y-cut select": 
				k = 0; 
				for(let j = 0; j < gr.ele.length; j++){
					let el = gr.ele[j];
					switch(el.name){
					case "True Value": grid_value_true = el.grid_value; break;
					case "CI min": grid_value_CImin = el.grid_value; break;
					case "CI max": grid_value_CImax = el.grid_value; break;
					}
				}
				break;
			}
				
			let el = gr.ele[k];
			cut_name = el.name;
			
			let value_x = el.value_x;
			let value_y = el.value_y;
			let grid_value = el.grid_value;
			
			let NX = value_x.length;
			let NY = value_y.length;
					
			switch(inter.scan_view.te){
			case "2d plot":
				{
					let grx = 1+Math.floor(200/NX);
					let gry = 1+Math.floor(200/NY);
					
					grid_on = true;
					
					data.push({type:"GridBack", x:gr.xmin, y:gr.ymin, x2:gr.xmax, y2:gr.ymax});
					
					for(let jj = 0; jj < NY-1; jj++){
						for(let ii = 0; ii < NX-1; ii++){
							let xmi = value_x[ii], xma = value_x[ii+1];
							let ymi = value_y[jj], yma = value_y[jj+1];
							let dx = xma-xmi;
							let dy = yma-ymi;
							
							let val1 = grid_value[jj*NX+ii];
							let val2 = grid_value[jj*NX+ii+1];
							let val3 = grid_value[(jj+1)*NX+ii];
							let val4 = grid_value[(jj+1)*NX+ii+1];
							
							for(jjg = 0; jjg < gry; jjg++){
								for(iig = 0; iig < grx; iig++){
									let x = xmi+dx*iig/grx;
									let y = ymi+dy*jjg/gry;
									
									let px = (iig+0.5)/grx, py = (jjg+0.5)/gry;
									let value = 0, nvalue = 0, n = 0, dist;
									
									if(val1 != false){
										value += (1-px)*(1-py)*val1;
										nvalue += (1-px)*(1-py);
										n++;
									}
									else dist = px+py;
									
									if(val2 != false){
										value += (px)*(1-py)*val2;
										nvalue += (px)*(1-py);
										n++;
									}
									else dist = (1-px)+py;
									
									if(val3 != false){
										value += (1-px)*(py)*val3;
										nvalue += (1-px)*(py);
										n++;
									}
									else dist = px+(1-py);
									
									if(val4 != false){
										value += (px)*(py)*val4;
										nvalue += (px)*(py);
										n++;
									}
									else dist = (1-px)+(1-py);
									
									if(n == 4 || (n == 3 && dist > 1)){
										data.push({type:"GridEle", x:x, y:y, x2:x+dx/grx, y2: y+dy/gry, value:value/nvalue}); 
									}
								}
							}
						}
					}
					
					for(let jj = 0; jj < NY; jj++){
						for(let ii = 0; ii < NX; ii++){
							if(grid_value[jj*NX+ii] == false){
								data.push({type:"GridNoRun", x:value_x[ii], y:value_y[jj]}); 
							}
						}
					}		
				}
				break;
				
			case "x-cut":
				{
					cut_on = "x";
					
					// Determines if true values all the same
					let true_all_same = false;
					if(grid_value_true){
						true_all_same = true;
						for(let j = NY-1; j >= 0; j--){
							for(let i = 0; i < NX; i++){
								if(grid_value_true[j*NX+i] != grid_value_true[0*NX+i]) true_all_same = false;
							}
						}
					}
								
					for(let j = NY-1; j >= 0; j--){
						let f = j/(NY-1);
						
						let po = [];
						for(let i = 0; i < NX; i++){
							let val = grid_value[j*NX+i];
							if(val != false) po.push({x:value_x[i],y:val});
						}
						
						let col;
						if(gr.red_grid == "true") col = get_red_shade(f);
						else col = get_blue_shade(f);		
					
						if(po.length > 0){
							data.push({type:"Line", col:col, point:po, dash:0, thick:2});
							key.push({type:"Line", te:String(value_y[j]), col:col});
						}
						
						if(grid_value_true && (!true_all_same || j == 0)){
							let col2 = col; if(true_all_same) col2 = BLACK;
							
							let po = [];
							for(let i = 0; i < NX; i++){
								let val = grid_value_true[j*NX+i];
								if(val != false) po.push({x:value_x[i],y:val});
							}
							
							if(po.length > 0){
								data.push({type:"Line", col:col2, point:po, dash:1, thick:1});
							}
						}
					}
				}
				break;
			
			case "x-cut select":
				{
					cut_on = "x";
				
					let col = BLUE;
					if(gr.red_grid == "true") col = RED;
					
					let j = gr.x_cut_set_sel.value;
					
					if(!grid_value_CImin){
						let po = [];
						for(let i = 0; i < NX; i++){
							let val = grid_value[j*NX+i];
							if(val != false) po.push({x:value_x[i],y:val});
						}
						if(po.length > 0){
							data.push({type:"Line", col:col, point:po, dash:0, thick:2});
						}
					}
					else{
						for(let i = 0; i < NX; i++){
							let k = j*NX+i;
							let val = grid_value[k];
							if(val != false){
								data.push({type:"Cross", col:BLACK, x:value_x[i], y:val});
								
								let min = grid_value_CImin[k];
								let max = grid_value_CImax[k];							
								data.push({type:"ErrorBar", x:value_x[i], ymin:min, y:val, ymax:max, col:BLACK});
							}									
						}
					}
							
					if(grid_value_true){
						let po = [];
						for(let i = 0; i < NX; i++){
							let val = grid_value_true[j*NX+i];
							if(val != false) po.push({x:value_x[i],y:val});
						}
						
						if(po.length > 0){
							data.push({type:"Line", col:col, point:po, dash:1, thick:2});
						}
					}
				}
				break;
				
			case "y-cut":
				{
					cut_on = "y";
					
					// Determines if true values all the same
					let true_all_same = false;
					if(grid_value_true){
						true_all_same = true;
						for(let i = NX-1; i >= 0; i--){
							for(let j = 0; j < NY; j++){
								if(grid_value_true[j*NX+i] != grid_value_true[j*NX+0]) true_all_same = false;
							}
						}
					}
					
					for(let i = NX-1; i >= 0; i--){
						let f = i/(NX-1);
							
						let po = [];
						for(let j = 0; j < NY; j++){
							let val = grid_value[j*NX+i];
							if(val != false) po.push({x:value_y[j],y:val});
						}
						
						let col;
						if(gr.red_grid == "true") col = get_red_shade(f);
						else col = get_blue_shade(f);		
					
						if(po.length > 0){
							data.push({type:"Line", col:col, point:po, dash:0, thick:2});
							key.push({type:"Line", te:String(value_x[i]), col:col});
						}
						
						if(grid_value_true && (!true_all_same || i == 0)){
							let col2 = col; if(true_all_same) col2 = BLACK;
							
							let po = [];
							for(let j = 0; j < NY; j++){
								let val = grid_value_true[j*NX+i];
								if(val != false) po.push({x:value_y[j],y:val});
							}
							
							if(po.length > 0){
								data.push({type:"Line", col:col2, point:po, dash:1, thick:1});
							}
						}
					}
				}
				break;
				
			case "y-cut select":
				{
					cut_on = "y";
				
					let col = BLUE;
					if(gr.red_grid == "true") col = RED;
					
					let i = gr.y_cut_set_sel.value;
					
					if(!grid_value_CImin){
						let po = [];
						for(let j = 0; j < NY; j++){
							let val = grid_value[j*NX+i];
							if(val != false) po.push({x:value_y[j],y:val});
						}
						if(po.length > 0){
							data.push({type:"Line", col:col, point:po, dash:0, thick:2});
						}
					}
					else{
						for(let j = 0; j < NY; j++){
							let k = j*NX+i;
							let val = grid_value[k];
							if(val != false){
								data.push({type:"Cross", col:BLACK, x:value_y[j], y:val});
								
								let min = grid_value_CImin[k];
								let max = grid_value_CImax[k];							
								data.push({type:"ErrorBar", x:value_y[j], ymin:min, y:val, ymax:max, col:BLACK});
							}									
						}
					}
							
					if(grid_value_true){
						let po = [];
						for(let j = 0; j < NY; j++){
							let val = grid_value_true[j*NX+i];
							if(val != false) po.push({x:value_y[j],y:val});
						}
						
						if(po.length > 0){
							data.push({type:"Line", col:col, point:po, dash:1, thick:2});
						}
					}
				}
				break;
			}
		}
		else{  // Normal plot
			for(let i = 0; i < gr.ele.length; i++){
				let el = gr.ele[i];
			
				if(el.type == "grid") error("Should not be grid");
			
				let dash = 0;
				switch(el.line_type){
				case "solid": dash = 0;	break;
				case "dashed": dash = 1; break;
				case "dotted": dash = 2; break;
				}
				
				let thick = Number(gr.lw)/2;
				
				switch(el.type){
				case "point": 
					{
						let po = [];
						for(let j = 0; j < el.pos.length; j++){
							let pos = el.pos[j];
				
							switch(el.point_type){
							case "cross":
								data.push({type:"Cross", col:el.col, x:Number(pos.x), y:Number(pos.y)});
								break;
							
							default:
								error("point type not recognised");
								break;
							}
						}		
						if(el.key != "") key.push({type:"Cross", te:el.key, col:el.col});
					}
					break;
					
				case "line": 
					{
						let po = [];
						for(let j = 0; j < el.pos.length; j++){
							let pos = el.pos[j];
							po.push({x:Number(pos.x),y:Number(pos.y)});
						}		
						
						if(po.length > 0){
							data.push({type:"Line", col:el.col, point:po, dash:dash, thick:thick});
							if(el.key != "") key.push({type:"Line", te:el.key, col:el.col});
						}
					}
					break;
					
				case "x-error":
					for(let j = 0; j < el.pos.length; j++){
						let po = el.pos[j];
						data.push({type:"HErrorBar", y:Number(po.y), xmin:Number(po.min), x:Number(po.x), xmax:Number(po.max), col:el.col}); 
					}
					break;
					
				case "y-error":
					for(let j = 0; j < el.pos.length; j++){
						let po = el.pos[j];
						data.push({type:"ErrorBar", x:Number(po.x), ymin:Number(po.min), y:Number(po.y), ymax:Number(po.max), col:el.col}); 
					}
					break;
				
				case "vert-line": 
					for(let j = 0; j < el.pos.length; j++){
						let po = el.pos[j];
						data.push({col:GREY, thick:1, x:Number(po.x), type:"VertZigZagLine"});
					}
					break;
					
				default:
					error("Type not recognised: "+el.type);
					break;
				}
			}
		}
	
		let op;
	
		switch(cut_on){
		case "x":
			op = {x_label:gr.x_label, x_param:true, y_label:cut_name, key:key, log_x:gr.log_x, log_y:false};

			if(gr.xmin && gr.xmax){
				op.def_xrange = { min:Number(gr.xmin), max:Number(gr.xmax)}; 
			}
			break;
		
		case "y":
			op = {x_label:gr.y_label, x_param:true, y_label:cut_name, key:key, log_x:gr.log_y, log_y:false};
					
			if(gr.ymin && gr.ymax){
				op.def_xrange = { min:Number(gr.ymin), max:Number(gr.ymax)}; 
			}
			break;
			
		default:		
			op = {x_label:gr.x_label, x_param:true, y_label:gr.y_label, y_param:true, key:key, log_x:gr.log_x, log_y:gr.log_y};

			if(gr.xmin && gr.xmax){
				op.def_xrange = { min:Number(gr.xmin), max:Number(gr.xmax)}; 
			}
		
			if(gr.ymin && gr.ymax){
				op.def_yrange = { min:Number(gr.ymin), max:Number(gr.ymax)}; 
			}
			break;
		}
		
		if(grid_on){
			op.zmin = gr.zmin;
			op.zmax = gr.zmax;
			op.red_grid = gr.red_grid;
			
			inter.graph.define("Grid","Grid",data,op);
		}
		else{
			if(gr.y_label == ""){ op.no_y_expand = true; op.yaxis = false;} // For tornado plots
		
			inter.graph.define("Line plot","Graph",data,op);
		}
		
		inter.graph.init = true;
	}		
				
	let dy = scalable_dy(cy,lay);
				
	inter.graph.create(cx,cy,graph_width-right_menu_width,dy,lay);
		
	lay.add_corner_button([["Report","Grey","SimStudyReport"]],{x:lay.dx-button_margin.dx, y:lay.dy-button_margin.dy});
}


/// Determines if a report is being generated
function get_report()
{
	if(inter.get_image != undefined) return true;
	return false;
}


/// Adds a figure to the page
function add_page_fig(title,subfig,page,single)
{
	let n = subfig.length;
	
	let ncol = 2;
	if(n <= 2 && single == true) ncol = 1;
	else{
		if(n <= 6) ncol = 2;
		else ncol = 3;
	}
	
	let nrow = Math.floor((n+ncol-1)/ncol);
	
	let dx = innerW_fig/ncol;
	let dy = ratio_fig*dx;	
	if(single && subfig[0].ratio != undefined) dy = subfig[0].ratio*dx;

	// Determines if a new page can be started
	let height = dy;
	if(title != "") height += title_h_fig;
	
	if(title != "") add_page_section_title(title,page);
	else add_page_gap(page,page_gap);
			
	for(let r = 0; r < nrow; r++){
		for(let c = 0; c < ncol; c++){
			let k = r*ncol+c;
			if(k < n){
				let sf = subfig[k];
				
				let el = {type:"subfig", x:c*dx, dx:dx, dy:dy, sf:sf, single:single};
				
				add_page_element(page,el);
			}
		}
		page[page.length-1].y += dy;
	}
	
	add_page_gap(page,page_gap);
}


/// Stores current page (so page can be reset)
function get_page_store()
{
	let page_store = { pa:inter.pa, text_size:inter.text_size_radio.value };
	let pag = inter.page[page_store.pa];
	
	if(pag.sub.length > 0){
		page_store.su = pag.index;
		let sub = pag.sub[pag.index];
		if(sub.sub && sub.sub.length > 0){
			page_store.susu = sub.index;
			let subsub = sub.sub[sub.index];
			
			if(subsub.sub && subsub.sub.length > 0){
				page_store.sususu = subsub.index;
			}
		}
	}

	page_store.sim_study_num = inter.sim_study_num;
	
	if(model.sim_study_data){
		page_store.sim_study_data = copy(model.sim_study_data);
	}
	
	page_store.scan_view = copy(inter.scan_view);

	let res = get_report_res();
	if(res != undefined) page_store.pf = copy(res.plot_filter);

	page_store.right_menu_width = right_menu_width;

	return page_store;
}
	
	
/// Starts generation of pdf
function start_pdf(page,report_name)
{
	inter.get_image = { page:page, report_name:report_name, menu_store:{page:copy(inter.page), page_name:copy(inter.page_name), pa:inter.pa}};

	let get_im = inter.get_image;
	
	const { jsPDF } = window.jspdf;
	get_im.doc = new jsPDF();
	
	// Works out number of images to get
	get_im.nsf = 0;
	get_im.sf_index = 0;
	for(let pa = 0; pa < page.length; pa++){
		let pag = page[pa];
		for(let e = 0; e < pag.ele.length; e++){
			let el = pag.ele[e];
			if(el.type == "subfig") get_im.nsf++;
		}
	}
	
	get_im.gen = false;
	get_im.mask = true;

	get_im.page_store = get_page_store();
	
	// Gets right margin
	right_menu_width = 12.5;
	generate_screen();

	// Turns off any filters
	let res = get_report_res();
	if(res != undefined){
		let pf = res.plot_filter;
		if(pf){
			for(let p = 0; p < pf.species.length; p++){
				pf.species[p].filter = [];
			}
		}
	}
	
	get_im.page = page;

	process_page_ele();
}


/// Gets the next image to be captured
function setup_image(sf)
{
	let get_im = inter.get_image;
	
	let newpa = {pa:sf.page, su:sf.su, susu:sf.susu, sususu:sf.sususu};
	
	if(sf.subpage != undefined) newpa.su = sf.subpage;
		
	if(sf.ss_num != undefined){
		inter.sim_study_num = sf.ss_num;
	
		if(sf.lay_num != undefined){
			let gr = model.sim_study_data[inter.sim_study_num];
			gr.layer_sel.value = sf.lay_num;
			inter.scan_view.te = sf.view;
		}
	}
	
	let res = get_report_res();
	if(sf.siminf != undefined) res = get_siminf_res(sf.siminf);
	
	if(res){
		let pf = res.plot_filter;
		
		if(sf.sel_param != undefined){	
			pf.sel_paramviewtype = {te:sf.type}; 
			
			let ppv = pf.pos_paramview;
				
			pf.sel_paramview = copy(ppv[sf.sel_param]);
		
			if(sf.type == "Distribution"){
				pf.sel_paramview.radio.value = copy(sf.sel_el);
			}
		}
	
		if(sf.sel_indview){
			pf.sel_indview = sf.sel_indview;
		}
		
		if(sf.sel_indeffview){
			pf.sel_indeffview = sf.sel_indeffview;
		}
		
		if(sf.ie_data_list != undefined){
			pf.sel_ie_data_view[sf.p].radio.value = sf.ie_data_list;
		}
		
		if(sf.ie_list != undefined){
			pf.sel_ie_view[sf.p].radio.value = sf.ie_list;
		}
	
		if(sf.sel_class != undefined){
			let pf2 = pf.species[sf.p];
			pf2.sel_class = copy(pf2.pos_class[sf.sel_class]);
		}
		
		if(sf.sel_view != undefined){
			pf.sel_view = {te:sf.sel_view, bub_off:true};
		}
		
		if(sf.sel_trans_view != undefined){
			pf.sel_trans_view = {te:sf.sel_trans_view, bub_off:true};
		}
		
		if(sf.sel_popdata != undefined){
			pf.sel_popdata = sf.sel_popdata;
		}
		
		if(sf.sel_poptransdata != undefined){
			pf.sel_poptransdata = sf.sel_poptransdata;
		}
	}
		
	inter.graph.reset();
	inter.text_size_radio.value = "Large";
	set_lab_sc(true);
	
	get_im.gen = true;
	change_page(newpa);
	get_im.gen = false;
	
	setTimeout(function(){ process_page_ele();},10);
}


/// Creates the final pdf report from the created images
function get_image_finish()
{
	restore_page();
	
	generate_screen();
	
	setTimeout(function(){ 
		let get_im = inter.get_image;
	
		get_im.doc.save(get_im.report_name);
		delete inter.get_image;
	},10);
}


/// Restores page 
function restore_page()
{
	let ps = inter.get_image.page_store;

	inter.text_size_radio.value = ps.text_size;
	set_lab_sc(true);
	inter.graph.reset();
	
	inter.sim_study_num = ps.sim_study_num;
	
	if(ps.sim_study_data){
		model.sim_study_data = ps.sim_study_data;
	}
	
	inter.scan_view = ps.scan_view;
		
	switch(inter.report_radio.value){
	case "Inference": model.inf_res.plot_filter = ps.pf; break;
	case "Simulation": model.sim_res.plot_filter = ps.pf; break;
	case "Post. Sim.": model.ppc_res.plot_filter = ps.pf; break;
	default: break;
	}

	let pa_new = {pa:ps.pa, su:ps.su, susu:ps.susu, sususu:ps.sususu};
	
	right_menu_width = ps.right_menu_width;
	
	inter.get_image.mask = false;
	change_page(pa_new);
	
	generate_screen();
}


/// Adds a new page
function add_new_page(page)
{
	let pa = {ele:[], y:0};

	page.push(pa);
}


/// Adds a title to a page
function add_main_title(te,page)
{
	add_new_page(page);
	
	let el = {type:"main_title", te:te, x:0, dx:innerW_fig, dy:main_h_fig};
	
	add_page_element(page,el);
	
	page[page.length-1].y += el.dy;
}


/// Ensures a gap so that content can be placed
function add_page_element(page,el)
{
	let dy = el.dy;
	
	let pa = page[page.length-1];
	if(pa.y != 0 && pa.y+dy >= innerH_fig){
		add_new_page(page);

		let ele = pa.ele;
		if(ele.length > 0){
			let e = ele.length-1;
			while(e >= 0 && (ele[e].type == "title" || ele[e].type == "sec_title" || ele[e].type == "gap")) e--;
			
			e++;
			while(e < ele.length && ele[e].type == "gap") e++;
			
			if(e < ele.length){
				let pa_new = page[page.length-1];
	
				// Copies across title from previous page
				for(let ee = e; ee < ele.length; ee++){
					let el = copy(ele[ee]);
					
					el.y = pa_new.y;
					pa_new.ele.push(el);
					pa_new.y += el.dy;
				}
				
				ele.length = e;
			}
		}	
	}
	
	pa = page[page.length-1];
	
	if(!(pa.y == 0 && el.type == "gap")){
		el.y = pa.y;
	 
		pa.ele.push(el);
	}
}


/// Adds a title to a page
function add_page_title(te,page)
{
	if(page.length == 0) add_new_page(page);

	{
		let el = {type:"title", te:te, x:0, dx:innerW_fig, dy:title_h_fig};
	
		add_page_element(page,el);
	
		page[page.length-1].y += el.dy;
	}
	
	add_page_gap(page,page_gap);
}


/// Adds a page gap
function add_page_gap(page,si)
{
	let el = {type:"gap",  x:0, dx:innerW_fig, dy:si};

	add_page_element(page,el);
	if(page[page.length-1].ele.length > 0){
		page[page.length-1].y += el.dy;
	}
}


/// Adds a section title
function add_page_section_title(te,page)
{
	if(page.length == 0) add_new_page(page);

	{
		let el = {type:"sec_title", te:te, x:0, dx:innerW_fig, dy:title_h_fig};

		add_page_element(page,el);
	
		page[page.length-1].y += el.dy;
	}
	
	add_page_gap(page,page_gap);
}


/// Adds a text to a page
function add_page_text(te,page)
{
	let el = {type:"text", te:te, x:0, dx:innerW_fig, dy:text_h_fig};
	
	add_page_element(page,el);
	
	page[page.length-1].y += el.dy;
}


/// Adds a text to a page
function add_page_small_text(te,page)
{
	let el = {type:"smalltext", te:te, x:0, dx:innerW_fig, dy:text_smallh_fig};
	
	add_page_element(page,el);
	
	page[page.length-1].y += el.dy;
}


/// Gets the result used by the report
function get_report_res()
{
	switch(inter.report_radio.value){
	case "Inference":	return model.inf_res;
	case "Simulation": return model.sim_res; 
	case "Post. Sim.": return model.ppc_res;
	default: break;
	}
}


/// Gets the result based on siminf
function get_siminf_res(siminf)
{
	switch(siminf){
	case "inf":	return model.inf_res;
	case "sim": return model.sim_res; 
	case "ppc": return model.ppc_res;
	default: error("Option not recognised"); break;
	}
}

/// Outputs introduction
function report_intro(page)
{
	let value = inter.report_radio.value;
	let val = value;
	switch(val){
	case "Post. Sim.": val = "Posterior simulation"; break;
	case "Sim. Study": val = "Simulation study"; break;
	}
	
	let title = val+" report";
		
	add_main_title(title,page);
	
	if(value == "Sim. Study"){
		let ssi = model.sim_study_info;
	
		add_page_text("This report provides an overall summary of analysis performed on "+ssi.time+".",page);
	
		add_page_text("It was generated by "+ssi.version+".",page);
	
		add_page_text("",page);
		return;
	}
	
	let res = get_report_res();
	
	add_page_text("This report provides an overall summary of analysis performed on "+res.plot_filter.time_proc+".",page);
	
	add_page_text("It was generated by "+res.plot_filter.version_proc+".",page);

	let det = res.plot_filter.details;
	
	{
		let alg = det.algorithm.value;
		if(alg == "gillespie") alg = "Modified Gillespie";
		let desc = "Algorithm: "+alg+" ";
	
		switch(det.algorithm.value){
		case "gillespie":
			if(det.number > 1) desc += "(# sim = "+det.number+")";
			break;
			
		case "DA-MCMC": 
			desc += "(# update = "+det.sample+", # chain = "+det.nchain+")"; 
			break;
			
		case "PAS-MCMC":
			desc += "(# update = "+det.sample+", # part = "+det.npart+", update per gen. = "+det.gen_update+"%)"; 
			break;
	
		case "ABC":
			desc += "(# sample = "+det.abcsample+", frac = "+det.accfrac+")";
			break;
		
		case "ABC-SMC":
			desc += "(# sample = "+det.abcsample+", num. gen. = "+det.numgen+")";
			break;
			
		default:
			break;
		}
		add_page_text(desc,page);
	}
	
	{
		let desc = "Time range: "+det.t_start+" — "+det.t_end+" (timestep "+det.timestep+")" ;
		if(value == "Post. Sim."){
			desc = "Time range: "+det.ppc_t_start+" — "+det.ppc_t_end+" (timestep "+det.timestep+")" ;
		}
		
		add_page_text(desc,page);
	}

	add_page_text("",page);
	add_page_text("",page);
}


/// Sets the data specification for a simulation study
function report_data_spec(page)
{
	add_page_title("Specification",page)
		
	let ssi = model.sim_study_info;
		
	add_page_section_title("Details",page);
		 
	add_page_small_text("Type: "+ssi.type,page);
	add_page_small_text("Command: "+ssi.command,page);
	add_page_small_text("Directory: "+ssi.directory,page);
	add_page_small_text("Specifiation file: "+ssi.spec_file,page);
	
	add_page_section_title("Specification",page);
	for(let i = 0; i < ssi.spec_info.length; i++){
		add_page_small_text(ssi.spec_info[i],page);
	}
	
	add_page_section_title("Simulated data",page);
	for(let i = 0; i < ssi.data_sim.length; i++){
		add_page_small_text(ssi.data_sim[i],page);
	}
	
	add_page_gap(page,page_gap_big);
	add_page_gap(page,page_gap_big);
}

/// Output compartmental model
function report_desc(page)
{
	let te = model.description.te;
	if(te == default_desc) return;
	
	add_page_title("Description",page);
	
	// Gets ratio of description page
	let dx = page_char_wid-menu_width-2*corner.x-5;
	let lay = new Layer("",0,0,dx,0,{});
	lay.inner_dx = dx;
	
	add_description_content(lay);
	
	let box = get_but_box(lay.but);
		
	let dy = box.ymax-box.ymin+2*trimy_mar;
	
	let ratio = dy/dx;
	if(ratio > ratio_max) ratio = ratio_max;
	
	let subfig = [];
	subfig.push({page:"Model", title:"", su:"Description", ratio:ratio});
		
	add_page_fig("",subfig,page,true);
	
	add_page_gap(page,page_gap_big);
}

		
/// Output compartmental model
function report_model(page)
{
	add_page_title("Model",page);
	
	for(let p = 0; p < model.species.length; p++){
		let subfig = [];
		let sp = model.species[p];
		
		for(let cl = 0; cl < sp.ncla; cl++){
			let claa = sp.cla[cl];
			subfig.push({page:"Model", title:claa.name, su:"Compartments", susu:p, sususu:cl});
		}
		
		let ti = "Species '"+sp.name+"'";
		if(model.species.length == 1) ti = "";
		
		add_page_fig(ti,subfig,page);
	}

	add_page_gap(page,page_gap_big);
}


/// Parameter distributions
function report_param(siminf,page)
{
	let res, page_name;
	switch(siminf){
	case "sim":
		add_page_title("Parameter values",page); 
		res = model.sim_res;
		page_name = "Simulation";
		break;
		
	case "inf":
		add_page_title("Parameter posteriors",page);
		res = model.inf_res;
		page_name = "Inference";
		break;
		
	case "ppc":
		add_page_title("Parameter distributions",page);
		res = model.inf_res;
		page_name = "Post. Simulation";
		break;
	}
	
	let pf = res.plot_filter;

	let ppv = pf.pos_paramview;
	
	let icor;
	
	// Determines if contain multivariate parameter
	let contains_multi = false;
	for(let i = 0; i < ppv.length; i++){
		let pv = ppv[i];
		if(pv.raw_param && pv.te != "Parameter") contains_multi = true;
	}

	// Plots for different parameters
	for(let i = 0; i < ppv.length; i++){
		let pv = ppv[i];

		if(pv.te == "Correlation") icor = i;
		
		if(pv.raw_param && pv.param != "too big"){
			{
				let ti = pv.te;
				let can;
				
				if(ti == "Parameter"){
					if(contains_multi) ti = "Univariate parameters";
					else ti = "";
				}
				else{
					ti = "[[picture]]"+ti;
				}
				
				let done = false;
				
				// Determines if histogram should be added
				if(pv.th != undefined){
					let par = res.param[pv.th];
					
					if(par.spline && par.spline.on == true){ // Possible views for splines
						let view = "Graph";
						if(par.ndep_cont > 1) view = "Graph (all)";
						
						let subfig = [];
						subfig.push({page:page_name, su:"Results", susu:"Parameters", siminf:siminf, sel_param:i, type:view});
						add_page_fig(ti,subfig,page,true);
						done = true;
					}
					else{					
						if(par.ndep_cont == 1){	
							let subfig = [];
							subfig.push({page:page_name, su:"Results", susu:"Parameters", siminf:siminf, sel_param:i, type:"Histogram"});
							add_page_fig(ti,subfig,page);
							done = true;
						}
					}
				}
				
				if(done == false && (siminf == "inf" || siminf == "ppc")){
					let subfig = [];
					for(let j = 0; j < pv.list.length; j++){
						let li = pv.list[j];
					
						subfig.push({page:page_name, su:"Results", susu:"Parameters", siminf:siminf, sel_param:i, sel_el:j, type:"Distribution"});
					}
					add_page_fig(ti,subfig,page);
				}					
			}
			
			{
				let subfig = [];
				let ratio = ((pv.list.length+1)*table_line_height+2*trimy_mar)/(graph_width-right_menu_width);
				if(ratio > ratio_max) ratio = ratio_max;
				
				subfig.push({page:page_name, su:"Results", susu:"Parameters", siminf:siminf, sel_param:i, ratio:ratio, type:"Statistics"});
				
				add_page_fig("",subfig,page,true);
			}
		}
	}
	
	if(icor != undefined){
		let num = num_checked(pf.param_check);
		
		if(num > 0){
			let pv = ppv[icor];
		
			add_page_gap(page,page_gap_big);

			let single = false;
			
			if(num >= 5) single = true; 
			
			let subfig = [];
			subfig.push({page:page_name, su:"Results", susu:"Parameters", siminf:siminf, sel_param:icor});
			add_page_fig("Correlations",subfig,page,single);
		}
	}
	
	add_page_gap(page,page_gap_big);
}


/// Parameter distributions
function report_ind_eff(page)
{
	let res = get_siminf_res("inf");

	let pf = res.plot_filter;

	let kk = find(pf.pos_indview,"te","Ind. Eff.");
	if(kk == undefined) return;
	
	add_page_title("Individual effects",page);

	for(let i = 0; i < pf.pos_indeffview.length; i++){
		let piv = pf.pos_indeffview[i];
		
		switch(piv.te){
		case "Pred. Acc.":
			{
				let subfig = [];
				for(let p = 0; p < pf.species.length; p++){
					let sdv = pf.sel_ie_data_view[p];
					for(let j = 0; j < sdv.list.length; j++){
						subfig.push({page:"Inference", su:"Results", susu:"Individuals", siminf:"inf", sel_indview:copy(pf.pos_indview[kk]), sel_indeffview:copy(piv), p:p, ie_data_list:j});
					}
				}
				add_page_fig("Prediction accuracy",subfig,page);
			}
			break;
			
		case "Dist. (log)":
			{
				let subfig = [];
				for(let p = 0; p < pf.species.length; p++){
					let sdv = pf.sel_ie_view[p];
					for(let j = 0; j < sdv.list.length; j++){
						subfig.push({page:"Inference", su:"Results", susu:"Individuals", siminf:"inf", sel_indview:copy(pf.pos_indview[kk]), sel_indeffview:copy(piv), p:p, ie_list:j});
					}
				}
				add_page_fig("Distribution",subfig,page);
				break;
			}
		}
	}
}


/// Population plots
function report_pop_plot(siminf,page)
{
	add_page_title("Population plots",page);

	let page_name = get_page_name(siminf);

	let res = get_siminf_res(siminf);

	let pf = res.plot_filter;

	let sel_view = "Graph";
	if(find(pf.pos_view,"te","Graph (CI)") != undefined) sel_view = "Graph (CI)";
		
	for(let p = 0; p < pf.species.length; p++){
		let subfig = [];
	
		let pf2 = pf.species[p];
		
		for(let cl = 0; cl < pf2.ncla; cl++){
			let claa = pf2.cla[cl];
		
			let sf = {page:page_name, p:p, title:claa.name, su:"Results", susu:"Populations", siminf:siminf, sel_class:cl, sel_view:sel_view};
			
			if(pf.species.length > 1) sf.sususu = p;
			subfig.push(sf);
		}
		
		for(let i = 0; i < pf.pos_popdata.length; i++){
			let ppd = pf.pos_popdata[i];
			if(ppd.p == p){
				let sf = {page:page_name, p:ppd.p, title:ppd.te, su:"Results", susu:"Populations", siminf:siminf, sel_popdata:copy(ppd), sel_view:"Data"};
				subfig.push(sf);
			}
		}
		
		let ti = "Species '"+pf2.name+"'";
		if(pf.species.length == 1) ti = "";
		
		add_page_fig(ti,subfig,page);
	}
	add_page_gap(page,page_gap_big);
}
	

/// Transition plots
function report_trans_plot(siminf,page)
{
	let res = get_siminf_res(siminf);
	
	let pf = res.plot_filter;
	
	let page_name = get_page_name(siminf);
	
	let sel_trans_view = "Graph";
	if(find(pf.pos_trans_view,"te","Graph (CI)") != undefined) sel_trans_view = "Graph (CI)";
	
	let trans_fl = false;
	for(let p = 0; p < pf.species.length; p++){
		let pf2 = pf.species[p];		
		for(let cl = 0; cl < pf2.ncla; cl++){
			let claa = pf2.cla[cl];
			if(claa.ntra > 0) trans_fl = true;
		}
	}
	
	if(trans_fl){
		add_page_title("Transition plots",page);
		
		for(let p = 0; p < pf.species.length; p++){
			let subfig = [];
		
			let pf2 = pf.species[p];
			
			for(let cl = 0; cl < pf2.ncla; cl++){
				let claa = pf2.cla[cl];
		
				if(claa.ntra > 0){
					let sf = {page:page_name, p:p, title:claa.name, su:"Results", susu:"Transitions", siminf:siminf, sel_class:cl, sel_trans_view:sel_trans_view};
				
					if(pf.species.length > 1) sf.sususu = p;
					subfig.push(sf);
				}
			}
			
			for(let i = 0; i < pf.pos_poptransdata.length; i++){
				let ppd = pf.pos_poptransdata[i];
			
				if(ppd.p == p){
					let sf = {page:page_name, p:ppd.p, title:ppd.te, su:"Results", susu:"Transitions", siminf:siminf, sel_poptransdata:copy(ppd), sel_trans_view:"Data"};
					subfig.push(sf);
				}
			}
			
			if(subfig.length > 0){
				let ti = "Species '"+pf2.name+"'";
				if(pf.species.length == 1) ti = "";
		
				add_page_fig(ti,subfig,page);
			}
		}
	}
	add_page_gap(page,page_gap_big);
}
	

/// Data source tables
function report_data(siminf,page)
{ 
	let supa;
	switch(siminf){
	case "sim": supa = "Setup"; break;
	case "inf": supa = "Data"; break;
	case "ppc": supa = "Population modification"; break;
	}
	
	let page_name = get_page_name(siminf);
	
	let nspecies = model.species.length;
	
	let fl = false;
	for(let p = 0; p < nspecies; p++){
		let list = get_source(siminf,p);
		if(list.length > 0) fl = true;	
	}
	
	if(fl){
		add_page_title(supa,page);
		
		for(let p = 0; p < nspecies; p++){
			let sp = model.species[p];
			
			let list = get_source(siminf,p);
			if(list.length > 0){				
				let subfig = [];
			
				let ratio = ((list.length+1)*table_line_height+2*trimy_mar)/(page_char_wid - menu_width);
				if(ratio > ratio_max) ratio = ratio_max;
				
				let sf = {page:page_name, su:supa, siminf:siminf, ratio:ratio, type:"Statistics"};
				if(nspecies > 1) sf.susu = p;
		
				subfig.push(sf);
				
				let ti = ""; 
				if(nspecies > 1) ti = sp.name;
			
				add_page_fig(ti,subfig,page,true);
			}
		}

		add_page_gap(page,page_gap_big);
	}
}
	

/// Parameter priors plots
function report_prior(page)
{
	add_page_title("Prior",page);
	
	let param_cat = get_param_cat("inf","only normal");
	
	let dy = 0;
	for(let i = 0; i < param_cat.length; i++){
		let list = param_cat[i].list;
		if(list.length > 0) dy += 1.2+list.length*prior_dy;
	}
		
	let subfig = [];
	
	let ratio = (dy+2*trimy_mar)/(page_char_wid - menu_width);
	if(ratio > ratio_max) ratio = ratio_max;
	
	let sf = {page:"Inference", su:"Prior", siminf:"inf", ratio:ratio, type:"Statistics"};
	subfig.push(sf);
	add_page_fig("",subfig,page,true);
	add_page_gap(page,page_gap_big);
}
	
	
/// Parameter mult plots
function report_param_mult(page)
{
	let num = 0;
	for(let i = 0; i < model.param.length; i++){
		let par = model.param[i];
		if(par.param_fac) num++;
	}
	
	if(num > 0){
		let dy = 6;
		let y = num*(1.4 + dy_spline_fac*2 + 2 + dy)-3.3;
		
		add_page_title("Parameter multipliers",page);
		
		let subfig = [];
	
		let ratio = (y+2*trimy_mar)/(page_char_wid - menu_width);
		if(ratio > ratio_max) ratio = ratio_max;
		
		let sf = {page:"Post. Simulation", su:"Parameter Mult.", siminf:"ppc", ratio:ratio, type:"Statistics"};
		subfig.push(sf);
		add_page_fig("",subfig,page,true);
		add_page_gap(page,page_gap_big);
	}
}

	
/// Gets page name from siminf
function get_page_name(siminf)
{
	switch(siminf){
	case "sim": return "Simulation";
	case "inf": return "Inference"; 
	case "ppc": return "Post. Simulation";
	}
	error("siminf not recognised");
}


/// Generates figures for sim study
function report_simstudy(page)
{
	add_page_title("Figures",page);
	
	let subfig = [];
	let sec_title = "";
	for(let i = 0; i < model.sim_study_data.length; i++){
		let gr = model.sim_study_data[i];
		
		if(sec_title != gr.sec_title){
			if(subfig.length > 0){
				add_page_figure(sec_title,subfig,page);
				subfig = [];
			}
			sec_title = gr.sec_title;
		}
	
		if(gr.layer_sel != undefined){
			for(let j = 0; j < gr.layer_list.length; j++){
				let ll = gr.layer_list[j];
				if(ll.name != "CI min" && ll.name != "CI max"){
					let sf = {page:"Sim. Study", title:ll.name, ss_num:i, lay_num:j, view:"2d plot"};
					subfig.push(sf);		
				}
			}
			
			{
				let ll = gr.layer_list[0];
				let sf = {page:"Sim. Study", title:ll.name, ss_num:i, lay_num:0, view:"x-cut"};
				subfig.push(sf);		
			}
		}
		else{
			let sub_ti = gr.title;
			if(begin_str(sub_ti,"Tornado plot")) sub_ti = "";
			if(begin_str(sub_ti,"Parameter")) sub_ti = "";
			let sf = {page:"Sim. Study", title:sub_ti, ss_num:i};
		
			subfig.push(sf);
		}
	}
	
	if(subfig.length > 0){
		add_page_figure(sec_title,subfig,page)
		subfig = [];
	}
}
	

/// Adds a figure to a page
function add_page_figure(sec_title,subfig,page)
{
	let title = sec_title; 
	
	if(title != "") title = "[[picture]]"+title;
	title = title.replace(/<e>/g,"");
	title = title.replace(/<\/e>/g,"");

	add_page_fig(title,subfig,page);
}

				
/// Creates a report from all the inferred results
function report() 
{
	let page = [];
	
	let val = inter.report_radio.value;
	
	switch(val){
	case "Sim. Study":
		report_intro(page);
		
		report_data_spec(page);
		
		report_model(page);
		
		report_simstudy(page);
		
		start_pdf(page,model.sim_study_info.report_name);
		return;
	}
	
	let siminf = get_report_res().siminf;
	
	report_intro(page);
	
	report_desc(page);
	
	report_model(page);

	report_param(siminf,page);
	
	report_pop_plot(siminf,page);

	report_trans_plot(siminf,page);
	
	if(siminf == "inf") report_ind_eff(page);
	
	report_data(siminf,page);
	
	if(siminf == "inf") report_prior(page);
	
	if(siminf == "ppc") report_param_mult(page);
	
	let name = "report.pdf";
	switch(siminf){
	case "sim": name = "simultion_report.pdf"; break;
	case "inf": name = "inference_report.pdf"; break;
	case "ppc": name = "post_sim_report.pdf"; break;
	}
	
	start_pdf(page,name);
}


/// Determines if content has been loaded
function contains_content()
{
	for(let l = 0; l < inter.layer.length; l++){
		let lay = inter.layer[l];
		let name = lay.name;
	
		switch(name){
		case "GraphContent": case "ParamPriorContent":
		case "DescriptionContent":
		case "ParamMultContent":
		case "TableContent":
		case "Compartment": case "Transition":	
			return true;
		}
	}
	
	return false;
}
	
	
/// Processes page elements until complete
function process_page_ele()
{
	let get_im = inter.get_image;
	if(get_im == undefined) return; 
	if(get_im.gen) return;
	if(!get_im.mask) return;
	
	let page = get_im.page;
	let doc = get_im.doc;
	
	for(let pa = 0; pa < page.length; pa++){
		let pag = page[pa];
		for(let e = 0; e < pag.ele.length; e++){
			let el = page[pa].ele[e];
		
			if(el.done != true){
				let xx = marx_fig+el.x;
				let yy = mary_top_fig+el.y;
				let dx = el.dx, dy = el.dy;
				
				switch(el.type){
				case "main_title":
					{
						doc.setFontSize(25);
						doc.setFont("helvetica","bold");
						doc.text(el.te, marx_fig+innerW_fig/2,yy+main_h_fig-2,'center');
							
						el.done = true;
					}
					break;
				
				case "title":
					{
						doc.setFontSize(18);
						doc.setFont("helvetica");
						
						let yyy = yy+title_h_fig-2;
						
						if(false){
							doc.text(el.te, marx_fig,yyy);
							doc.setDrawColor(0,0,0);
							doc.setLineWidth(0.2);
							doc.line(marx_fig,yyy+2,marx_fig+innerW_fig,yyy+2);
						}
						else{
							doc.setFillColor(0,0,0);
							doc.rect(xx-1.5,yy,dx+3,dy,'F');
							
							doc.setTextColor("#ffffff")
							doc.text(el.te, marx_fig,yyy);
							doc.setTextColor("#000000")
						}
						
						el.done = true;
					}
					break;
					
				case "sec_title":
					{
						let yyy = yy+title_h_fig-2;
						
						let te = el.te;
						
						if(begin_str(te,"[[picture]]")){
							let can = get_title_pic(te.substr(11)); 
							let ddy = el.dy;
							let ddx = ddy*can.width/can.height;
							doc.addImage(can,'PNG',marx_fig,yy,ddx,ddy);
						}
						else{
							doc.setFontSize(13);
							doc.setFont("helvetica");
							doc.text(el.te, marx_fig,yyy);
						}
						
						doc.setDrawColor(0,0,0);
						doc.setLineWidth(0.2);
						doc.line(marx_fig,yyy+2,marx_fig+innerW_fig,yyy+2);
						
						el.done = true;
					}
					break;
					
				case "text":
					{
						doc.setFontSize(12);
						doc.setFont("helvetica", "normal");
						doc.text(el.te,marx_fig,yy+text_h_fig-1);
						el.done = true;
					}
					break;
					
				case "smalltext":
					{
						doc.setFontSize(8);
						doc.setFont("helvetica", "normal");
						doc.text(el.te,marx_fig,yy+text_smallh_fig-1);
						el.done = true;
					}
					break;
					
				case "gap":
					el.done = true;
					break;
				
				case "subfig":
					if(el.done == undefined){
						el.done = "doing";
						setup_image(el.sf);
						return;
					}
					else{
						if(el.done == "doing"){
							if(inter.graph.type == "No Graph"){
								doc.setFontSize(8);
								doc.setFont("helvetica","bold");
								doc.text(inter.graph.op.label,xx+dx/2,yy+dy/2,'center');
							}
							else{
								if(!contains_content()) return;
								//if(inter.graph.init != true && subtab_name() == "Results") return;
								
								get_im.gen = true;
								let fac = 1;
							
								switch(inter.report_res.te){
								case "Normal": fac = 1; break;
								case "High": fac = 3; break;
								}
								
								let type = "MAKEFIG";
								if(el.sf.ratio != undefined){
									type = "MAKETABLE";
									fac = image_scale_factor;
								}
								
								if(el.single == true) fac = image_scale_factor;
								
								let can = inter.graph.export_image(fac,type);
								if(can == undefined) return;
									
								get_im.gen = false;
								
								let w = can.width;
								let h = can.height;
								
								let x,y,ddx,ddy;
								if(w/h > dx/dy){ // Wider than space
									x = xx; y = yy + (dy-(dx*h/w))/2; ddx = dx; ddy = dx*h/w;
								}
								else{            // Taller than space
									x = xx+(dx-dy*w/h)/2; y = yy; ddx = dy*w/h; ddy = dy;
								}

								doc.addImage(can,'PNG',x,y,ddx,ddy);
							
								if(false){
									doc.setDrawColor(255,0,255);
									doc.rect(x,y,ddx,ddy);
								}
								
								let ti = el.sf.title;
								if(ti != undefined && ti != ""){
									let can = get_title_pic(ti); 
									let cdy = 0.1*ddy;
									let cdx = cdy*can.width/can.height;
								
									let gr = inter.graph;
									let op = gr.op;
								
									let sh = 0;
									if(tab_name() == "Sim. Study" && ((op.key && op.key.length > 0) || gr.colour_key)) sh = 0.06;
								
									doc.addImage(can,'PNG',x+ddx/2-cdx/2-sh*ddx,y+0.02*ddy,cdx,cdy);
								}
							}
							
							el.done = true;
								
							get_im.sf_index++;
						}
					}
					break;
					
				default: error(el.type+" type error"); break;
				}
			
				if(false){ // TURN OFF
					doc.setDrawColor(255,0,0);
					doc.rect(xx,yy,dx,dy);
				}
			}
		}
		
		if(pag.added != true && pa+1 < page.length){
			pag.added = true;
			doc.addPage();	
		}
	}
	
	get_image_finish();
}


/// Gets a picture for a title
function get_title_pic(te)
{
	let si = 4;
	let info = plot_param_info(te,si);
	
	let wid = Math.floor(info.w*inter.sca);
	let hei = Math.floor(1.6*si*inter.sca);

	let can = document.createElement('canvas');
	can.width = wid;
	can.height = hei;
	let cv = can.getContext('2d');

	if(false){
		cv.fillStyle = RED;
		cv.rect(0,0,wid,hei);
		cv.fill();
	}
	
	for(let i = 0; i < info.frag.length; i++){
		let fr = info.frag[i];
		
		let x = Math.floor(fr.x*inter.sca);
		let y = Math.floor(0.7*hei+fr.y*inter.sca);

		cv.font = fr.font;		
		
		cv.textAlign = 'left';
		cv.fillStyle = BLACK;
		cv.fillText(fr.te,x,y);
	}
	
	return can;
}
