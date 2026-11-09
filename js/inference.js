"use strict";
// Functions related to inference

/// Starts inference on a linux cluster
function run_cluster(file)
{
	let siminf;
	let details;
	switch(tab_name()){
	case "Simulation": siminf = "sim"; details = model.sim_details; break;
	case "Inference":
		siminf = "inf"; details = model.inf_details; 
		if(subsubtab_name() == "Extend"){
			siminf = "ext";
			details = model.inf_res.plot_filter.details;
		}
		break;
		
	case "Post. Simulation": 
		siminf = "ppc";
		details = model.inf_res.plot_filter.details;
		break;
		
	default: error("OPtion problem"); break;
	}
	
	let ncore;
	switch(siminf){
	case "sim":
		ncore = Number(details.number);
		break;
		
	case "inf": case "ext":
		switch(details.algorithm.value){
		case "DA-MCMC":
			ncore = Number(details.nchain)/Number(details.cha_per_core);
			break;
		case "PAS-MCMC":
			ncore = Number(details.npart)/Number(details.part_per_core);
			break;
		default: break;
		}
		break;
	}
	
	let line2="";
	if(ncore != 1){
		line2 += "mpirun -n ";
		if(ncore != undefined) line2 += ncore+" "; else line2 += "[cores] ";
	}		
	line2 += "./bici-para root/"+file;
	
	switch(siminf){
	case "sim": line2 += " sim"; break;
	case "inf": line2 += " inf"; break;
	case "ppc": line2 += " post-sim"; break;
	case "ext": line2 += " ext "+inter.inf_extend; break; 
	}
	
	let butte = "'⟨⟨COPY⟩⟩'"; if(line2 == inter.copied) butte = "'⟨⟨COPIED⟩⟩'";
	
	let te="";
	
	te += "• <b>Run</b> – Execute the saved BICI-script on a Linux cluster using:\n]><b>'"+line2+"</b>' ["+butte+",'CopyText|BB"+line2+"']\n";
	if(ncore == undefined) te += ">>(where '[cores]' is the number of CPU cores).\n";

	te += "• <b>Visualise</b> – Once BICI has run it puts its results into the script file. Copy this back to your local computer and load into the interface.";
	
	inter.help = { title:"Run BICI on Linux cluster", te:te, file:file};  
	inter.copied = undefined;	
	
	generate_screen();
}			


/// Starts ext on a linux cluster
function run_cluster_ext()
{
	let siminf;
	let details;
	switch(tab_name()){
	case "Post. Simulation": siminf = "ppc"; details = model.ppc_details; break;
	default: error("OPtion problem"); break;
	}
	
	let ncore;
	
	let line1 = "module load mpi/openmpi-x86_64";
	
	let line2="";
	if(ncore != 1){
		line2 += "mpirun -n ";
		if(ncore != undefined) line2 += ncore+" "; else line2 += "[cores] ";
	}		
	line2 += "./bici-para ";
	if(true) line2 += "[file.bici]";
	else line2 += "Execute/init.bici";

	switch(siminf){
	case "ppc": line2 += " post-sim"; break;
	}
	
//let te = "Extending inference can be done by a simple alteration to the command used to run BICI-script. Instead of 'inf' used for inference, 'ext <i>x</i>' tells BICI to generate more MCMC updates (on top of those already generated). Here <i>x</i> can either be a final number of updates or a percentage relative to the current update number.\n";
	
	let rpf = get_inf_res().plot_filter;
	let de = rpf.details;
	
	let ncore_sug = 4;
	switch(de.algorithm.value){
	case "DA-MCMC": ncore_sug = Number(de.nchain)/Number(de.cha_per_core); break;
	case "PAS-MCMC": ncore_sug = Number(de.npart)/Number(de.part_per_core); break;
	}
			
	te += "For example the command:\n";
	te += "]><b>"
	if(ncore_sug != 1) te += "mpirun -"+ncore_sug;
	te += " ./bici-para my-file.bici ext "+inter.inf_extend+"</b>\n";
	te += "would extend the number of updates to "+inter.inf_extend+".";
	
	inter.help = { title:"Extend inference on Linux cluster", te:te};  
	inter.copied = undefined;	
}			


/// Checks if some features have been disabled
function check_disable()
{
	let alg = model.inf_details.algorithm.value;
	switch(alg){
	case "ABC": case "ABC-SMC":
		for(let p = 0; p < model.species.length; p++){
			let source = get_source("inf",p);
			for(let j = 0; j < source.length; j++){
				switch(source[j].type){
				case "Compartment": case "Transition": 			
				case "Diag. Test":
					alertp("Individual-level data cannot be handled by the "+alg+" algorithm");
					return true;
				}
			}
		}
		break;
	}
	
	switch(alg){
	case "PMCMC":
		disactivated("Inferences with the PMCMC algorithm cannot be performed.");
		return true;
	
	case "ABC-MBP":
		disactivated("Inferences with the ABC-MBP algorithm cannot be performed.");
		return true;
	
	//case "PAS-MCMC":
		//disactivated("Inferences with the PAS-MBP algorithm cannot be performed.");
		//return true;
	
	case "Emulation":
		disactivated("Inferences with the emulation algorithm cannot be performed.");
		return true;
	}
	
	return false;
}


/// Checks that the initial start and end times and time-step are all consistent
function check_time_error()
{	
	let de;
	let pag = inter.page[inter.pa];
	switch(pag.name){
	case "Simulation": de = model.sim_details; break;
	case "Inference": de = model.inf_details; break;
	case "Post. Simulation": de = model.ppc_details; break;
	default: error("option not recognised2"); return;
	}
		
	let t_start = Number(de.t_start);
	let t_end = Number(de.t_end);
	
	if(de.ppc_t_start) t_start = Number(de.ppc_t_start);
	if(de.ppc_t_end) t_end = Number(de.ppc_t_end);
	
	let dt = Number(de.timestep);

	if((t_end - t_start)/dt > TI_DIV_MAX){
		alertp("The number of time divisions must be fewer than "+TI_DIV_MAX);
		return true;
	}
	
	if(t_start >= t_end){
		alertp("The start time must be before the end time.");
		return true;
	}
	
	let num = (t_end-t_start)/dt;
	if(dif(num,Math.round(num))){
		alertp("The difference between the start '"+t_start+"' and end '"+t_end+"' times is not a multiple of the time-step '"+dt+"'.");
		return true;
	}
	
	// Check spline times
	for(let th = 0; th < model.param.length; th++){
		let par = model.param[th];
		if(par.spline.on){
			let spl = par.spline;
			
			let gtimes = get_times(spl.knot,de,true);
		
			if(gtimes.err){
				return add_knot_warning(gtimes.msg,par);
			}
			
			let times = gtimes.times;
			
			if(times[0] > t_start){
				return add_knot_warning("The knot start time '"+times[0]+"' cannot be after '"+t_start+"'.",par);
			}
			
			if(spl.spline_radio.value == "Square"){	
				/*			
				if(times[times.length-1] == t_end){
					return add_knot_warning("For a square spline the last knot time cannot be at the end timepoint.",par);
				}
				*/
			}
			else{
				if(pag.name != "Post. Simulation"){
					if(times[times.length-1] < t_end){
						return add_knot_warning("The knot end time "+times[times.length-1]+" is less that "+t_end+".",par);
					}
				}
			}
			
			/*
			for(let i = 1; i < times.length-1; i++){
				if(times[i] < t_start || times[i] > t_end){
					return add_knot_warning("The knot time '"+times[i]+"' is outside the time range.",par);
				}
				
				if(times[i] == t_start){
					return add_knot_warning("The start knot time '"+times[i]+"' is set twice.",par);
				}
				
				if(times[i] == t_end){
					return add_knot_warning("The end knot time '"+times[i]+"' is set twice.",par);
				}
			}
			*/
			
			for(let i = 0; i < times.length-1; i++){
				if(times[i] > times[i+1]){
					return add_knot_warning("The knots must be time ordered.",par);
				}
			}				
		}
	}
	
	return false;
}


/// Warning for knot timings
function add_knot_warning(te,par)
{
	add_warning({mess:"Problem with knot times", mess2:"For parameter '"+par.full_name+"': "+te, par:par, warn_type:"KnotTimeProblem"});
	return true;
}


/// Checks that the timestep fits neatly into 
function check_timestep_fit(t,de)
{
	let t_start = Number(de.t_start);
	let dt = Number(de.timestep);
	let num = (t-t_start)/dt;
	if(dif(num,Math.round(num))) return false;
	
	return true;
}


/// Sets buttons used to start inference
function add_inf_start_buts(lay)
{
	//if(inter.running_status == true) return;
	
	let cx = corner.x;
	let cy = corner.y;
	
	if(inter.options == false){
		cy = lay.add_title("Start inference",cx,cy,{te:start_inf_text});
		
		cy += 1;
		
		cy = lay.add_subtitle("Time range",cx,cy,WHITE,{te:inf_time_range_text});
		cy = lay.add_paragraph("Set time range over which inference is performed:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
		let yy = cy-2.5;
		add_right_input_field(yy,"Start time",{type:"inf_t_start",update:true},lay);
		add_right_input_field(yy+3.5,"End time",{type:"inf_t_end",update:true},lay);

		cy += 4;
			
		cy = lay.add_subtitle("Time-step",cx,cy,WHITE,{te:sim_timestep});

		cy = lay.add_paragraph("Set the time-step:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
		yy = cy-2.5;
		add_right_input_field(yy,"Time-step",{type:"inf_timestep",update:true},lay);

		cy += 1;
		
		cy = lay.add_subtitle("Algorithm",cx,cy,WHITE,{te:inf_algorithm});

		let xx = 3, gap = 0.5;
		xx = lay.add_radio(xx,cy+0.1,"DA-MCMC","DA-MCMC",model.inf_details.algorithm,{back_col:WHITE});
		xx += gap;
	
		xx = lay.add_radio(xx,cy+0.1,"PAS-MCMC","PAS-MCMC",model.inf_details.algorithm,{back_col:WHITE});
		xx += gap;
		
		xx = lay.add_radio(xx,cy+0.1,"ABC","ABC",model.inf_details.algorithm,{back_col:WHITE});
		xx += gap;
			
		xx = lay.add_radio(xx,cy+0.1,"ABC-SMC","ABC-SMC",model.inf_details.algorithm,{back_col:WHITE});
		xx += gap;
			
		xx = lay.add_radio(xx,cy+0.1,"PMCMC","PMCMC",model.inf_details.algorithm,{back_col:WHITE});
		xx += gap;
		
		//xx = lay.add_radio(xx,cy+0.1,"ABC-MBP","ABC-MBP",model.inf_details.algorithm,{back_col:WHITE});
		//xx += gap;
		
		//xx = lay.add_radio(xx,cy+0.1,"HMC","HMC",model.inf_details.algorithm,{back_col:WHITE});
		
		xx = lay.add_radio(xx,cy+0.1,"Emulation","Emulation",model.inf_details.algorithm,{back_col:WHITE});

		cy += 2.5;

		let gapop = 1;
			
		switch(model.inf_details.algorithm.value){
		case "DA-MCMC":
			{
				cy = lay.add_subtitle("Updates",cx,cy,WHITE,{te:sample_text});

				cy = lay.add_paragraph("Set the number of MCMC updates:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Updates",{type:"inf_sample",update:true},lay);
			}
			cy += gapop;	

			{			
				cy = lay.add_subtitle("Chains",cx,cy,WHITE,{te:sample_text});
			
				cy = lay.add_paragraph("Set the number of MCMC chains:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Chains",{type:"inf_chain",update:true},lay);
			}
			break;
		
		case "PAS-MCMC":
			{
				cy = lay.add_subtitle("Updates",cx,cy,WHITE,{te:pas_sample_text});

				cy = lay.add_paragraph("Set the number of MCMC updates:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Updates",{type:"inf_sample",update:true},lay);
			}
			
			cy += gapop;	
			
			{
				cy = lay.add_subtitle("Particles",cx,cy,WHITE,{te:particle_text});
			
				cy = lay.add_paragraph("Set the number of particles:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Particles",{type:"inf_npart",update:true},lay);
			}
			
			cy += gapop;	

			{
				cy = lay.add_subtitle("Updates per generation",cx,cy,WHITE,{te:gen_update_text});
				
				cy = lay.add_paragraph("Set the number of updates per generation as a percentage of MCMC updates:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Percentage",{type:"inf_gen_update",update:true},lay);
			}
			break;
			
		case "ABC":
			{
				cy = lay.add_subtitle("Samples",cx,cy,WHITE,{te:abc_sample_text});

				cy = lay.add_paragraph("Set the number of samples:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Samples",{type:"inf_abcsample",update:true},lay);
			}
			
			cy += gapop;
			
			{
				cy = lay.add_subtitle("Acceptance",cx,cy,WHITE,{te:acceptance_text});

				cy = lay.add_paragraph("Set the acceptance fraction:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Fraction",{type:"inf_accfrac",update:true},lay);
			}
			break;
			
		case "ABC-SMC":
			{
				cy = lay.add_subtitle("Samples",cx,cy,WHITE,{te:abc_sample_text});

				cy = lay.add_paragraph("Set the number of samples:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Samples",{type:"inf_abcsample",update:true},lay);
			}
			
			cy += gapop;

			{
				cy = lay.add_subtitle("Generations",cx,cy,WHITE,{te:abc_gen_text});

				cy = lay.add_paragraph("Set the number of generations:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
				yy = cy-2.5;
				add_right_input_field(yy,"Generations",{type:"inf_numgen",update:true},lay);
			}
			break;
		}

		cy += gapop;	
		
		cy = run_local(cx,cy,model.inf_details,lay);
	
		cy += gapop;	
		
		add_corner_link("> Further options","Options",lay);
		
		let but = "Start";
		if(model.inf_details.run_local.value != "Yes") but = "Save";
		
		lay.add_corner_button([[but,"Grey","StartInference"]],{x:lay.dx-button_margin.dx, y:lay.dy-button_margin.dy});
	}
	
	let alg = model.inf_details.algorithm.value;
	
	if(inter.options == true){
		let te = "Further options for the "+alg+" algorithm";
		
		cy = lay.add_title(te,cx,cy,{te:further_inf_text});
		
		cy += 1;
		
		let gap = 1.8;
		if(alg == "DA-MCMC" || alg == "PAS-MCMC") gap = 1;
		
		switch(alg){
		case "DA-MCMC": case "PAS-MCMC": 
			{
				cy = lay.add_subtitle("Output parameter sample number",cx,cy,WHITE,{te:param_sample_text});
				
				cy = lay.add_paragraph("Set the number of parameter samples to be generated:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
				let yy = cy-2.5;
				add_right_input_field(yy,"Param. samples output",{type:"inf_output_param ",update:true},lay);

				cy += gap;
			
				cy = lay.add_subtitle("Output state sample number",cx,cy,WHITE,{te:state_sample_text});
				
				cy = lay.add_paragraph("Set the number of state samples to be generated:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
				yy = cy-2.5;
				add_right_input_field(yy,"State samples output",{type:"inf_outputstate",update:true},lay);
				
				cy += gap;
				
				if(alg == "DA-MCMC"){
					cy = lay.add_subtitle("Chains per core",cx,cy,WHITE,{te:chain_per_core_text});
				
					cy = lay.add_paragraph("Set the number of chains to be run on each CPU core:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
					yy = cy-2.5;
					add_right_input_field(yy,"Chains per core",{type:"inf_cha_per_core",update:true},lay);
				}
				
				if(alg == "PAS-MCMC"){
					cy = lay.add_subtitle("Particles per core",cx,cy,WHITE,{te:part_per_core_text});
				
					cy = lay.add_paragraph("Set the number of particles to be run on each CPU core:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
					yy = cy-2.5;
					add_right_input_field(yy,"Particles per core",{type:"inf_part_per_core",update:true},lay);
				}
				
				cy += gap;
			}
			break;
			
		case "ABC-SMC":
			{
				cy = lay.add_subtitle("Acceptance",cx,cy,WHITE,{te:abcsmc_acceptance_text});
			
				cy = lay.add_paragraph("Set the acceptance fraction for each generation:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
				let yy = cy-2.5;
				add_right_input_field(yy,"Fraction",{type:"inf_accfracsmc",update:true},lay);
		
				cy += gap;
	
				cy = lay.add_subtitle("Kernel",cx,cy,WHITE,{te:kernel_text});
			
				cy = lay.add_paragraph("Set size of proposal kernel relative to the posterior:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
				yy = cy-2.5;
				add_right_input_field(yy,"Kernel size",{type:"inf_kernelsize",update:true},lay);
				
				cy += gap;
			}
			break;
		}
		
		//cy += gap;
	
		switch(alg){
		case "DA-MCMC": case "PAS-MCMC":
			{
				cy = lay.add_subtitle("Chain initialisation",cx,cy,WHITE,{te:chain_init_text});
				
				cy = lay.add_paragraph("Number of simulations used to generate chain initial state:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
				
				let yy = cy-2.5;
				add_right_input_field(yy,"Simulation number",{type:"chain_nsiminit",update:true},lay);
				cy += gap;
			}
			break;
		}
		
		switch(alg){
		case "DA-MCMC":
			{
				cy = lay.add_subtitle("Burn-in",cx,cy,WHITE,{te:burnin_text});
				
				cy = lay.add_paragraph("Annealing used during the burn-in phase:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
				
				let pos = [{te:"none"},{te:"scan"},{te:"power-auto"},{te:"log-auto"},{te:"power"}];
				
				let yy = cy-2.5;
				add_right_dropdown(yy,"Type",model.inf_details.anneal_type,pos,lay);
				
				let type = model.inf_details.anneal_type.te;
				
				switch(type){
				case "scan":
					{
						//cy += 1.5;
						
						//cy = lay.add_paragraph("Rate of annealing",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
						let yy = cy-2.5;
						add_right_input_field(yy,"Rate",{type:"anneal_rate",update:true},lay,9);
					}
					break;
					
				case "power":
					{
						//cy += 1.5;
						
						//cy = lay.add_paragraph("Power in annealing model",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
			
						let yy = cy-2.5;
						add_right_input_field(yy,"Power",{type:"anneal_power",update:true},lay,9);
					}
					break;
				}
				
				if(type != "scan"){
					cy += 1.5;
						
					cy = lay.add_paragraph("Set the number of updates for burn-in as a percentage of MCMC updates:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
		
					let yy = cy-2.5;
					add_right_input_field(yy,"Percentage",{type:"burnin_frac",update:true},lay);
				}
				
				cy += gap;
			}
			break;
			
		case "PAS-MCMC":
			{
				cy = lay.add_subtitle("Burn-in",cx,cy,WHITE,{te:burnin_text});
				
				cy = lay.add_paragraph("Set the number of updates for burn-in as a percentage of MCMC updates:",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);
	
				let yy = cy-2.5;
				add_right_input_field(yy,"Percentage",{type:"burnin_frac",update:true},lay);
				cy += gap;
			}	
			break;
		}
		
		switch(alg){
		case "DA-MCMC": case "PAS-MCMC":
			cy = set_sync(cx,cy,model.inf_details,lay);
			break;
		}
		
		cy = set_seed(cx,cy,"inf_seed",model.inf_details,lay);
	
		add_corner_link("> Advanced options","AdOptions",lay);
		
		lay.add_corner_button([["Done","Grey","OptionsDone"]],{x:lay.dx-button_margin.dx, y:lay.dy-button_margin.dy});
	}
	
	if(inter.options == "advanced") output_advanced_options("inf",lay);
}


/// Sets buttons used to start inference
function add_extend_start_buts(lay)
{
	let cx = corner.x;
	let cy = corner.y;
	
	cy = lay.add_title("Extend inference",cx,cy,{te:inf_extend_text});
	
	let gapop = 1;
		
	cy += gapop;	
	
	{
		cy = lay.add_subtitle("New update number",cx,cy,WHITE,{te:ext_percent_text});

		cy = lay.add_paragraph("Set the new number of MCMC updates (either as a value or a percentage):",lay.inner_dx-2*cx,cx,cy,BLACK,para_si,para_lh);

		let yy = cy-2.5;
		add_right_input_field(yy,"New updates",{type:"inf_extend",update:true},lay);
	}
	cy += gapop;	
	
	cy += gapop;	
	
	cy = run_local(cx,cy,model.inf_details,lay);
	
	cy += gapop;	
	
	lay.add_corner_button([["Extend","Grey","StartEXT"]],{x:lay.dx-button_margin.dx, y:lay.dy-button_margin.dy});
}


/// Adds a link in the corner of the page
function add_corner_link(te,ac,lay)
{
	let si = 0.8;
	let fo = get_font(si);
	let w = text_width(te,fo);
	lay.add_button({te:te, x:corner.x, y:lay.dy-2, dx:w+0.2, dy:1, type:"Link", ac:ac, si:si, font:fo});
}


/// Reduces the number of sim study plot
function left_sim_study()
{
	inter.sim_study_num--;
	if(inter.sim_study_num < 0) inter.sim_study_num = model.sim_study_data.length-1;
	inter.graph.init = undefined;
}
	
	
/// Increases the number of sim study plot
function right_sim_study()
{
	inter.sim_study_num++;
	if(inter.sim_study_num == model.sim_study_data.length) inter.sim_study_num = 0;
	inter.graph.init = undefined;
}


/// Adds the graphs from simulation study
function add_sim_study_buts(lay)
{
	let cx = corner.x;
	let cy = corner.y;
	
	let title = "Simulation study plot ("+(inter.sim_study_num+1)+" / "+ model.sim_study_data.length+")";
	
	cy = lay.add_title(title,cx,cy,{te:ind_sing_tt_plot_text});
	cy += 1;

	if(inter.graph.init != true){
		let data=[];
		
		if(inter.sim_study_num >= model.sim_study_data.length){
			inter.sim_study_num = 0;
		}
		
		let gr = model.sim_study_data[inter.sim_study_num];
		
		for(let i = 0; i < gr.ele.length; i++){
			let el = gr.ele[i];
		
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
							data.push({type:"Cross", col:el.col, key_na:gr.key, x:Number(pos.x), y:Number(pos.y)});
							break;
						
						default:
							error("point type not recognised");
							break;
						}
					}		
				}
				break;
				
			case "line": 
				{
					let po = [];
					for(let j = 0; j < el.pos.length; j++){
						let pos = el.pos[j];
						po.push({x:Number(pos.x),y:Number(pos.y)});
					}		
					data.push({type:"Line", col:el.col, key_na:gr.key, point:po, dash:dash, thick:thick});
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
			}
		}
		
		let op = {x_label:gr.x_label, x_param:true, y_label:gr.y_label, y_param:true};

		inter.graph.define("Line plot","Graph",data,op);
		inter.graph.init = true;
	}		
				
	let dy = scalable_dy(cy,lay);
				
	inter.graph.create(cx,cy,graph_width-right_menu_width,dy,lay);
		
	//lay.add_corner_button([["Back","Grey","CancelViewInd"]],{x:lay.dx-button_margin.dx, y:lay.dy-button_margin.dy});
}
