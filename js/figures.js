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
		let pic = figs.pic[subfig[i].pic];
		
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
	
		let pic = figs.pic[subfig[i].pic];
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
		
		let pic = figs.pic[fig.subfig[i].pic];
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
		te += "image="+figs.pic[i].toDataURL()+endl;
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
	
	for(let i = 0; i < npics; i++){
		let im = get_equal_val("image",lines[2+nfigs+i]);
		figs.pic[i] = new Image();
    figs.pic[i].src = im;
	}
	figs.sel = 0;
	
	initialise_pages();
	
	generate_screen();
	
	change_page({pa:"Figures"});
	
	return true;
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
			
	figs.pic.push(pic);
}
