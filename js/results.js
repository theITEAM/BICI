"use strict";
// Functions associated with loading up results from BICI


/// Finalises after the import file has been loaded
function results_finalise(result,per_start,per_end)
{
	average_finalise(result,per_start,per_end);
	
	delete result.hash_tl;
}


/// Adds information about the model into the results (such that results can be plotted)
function results_add_model(result,details,siminf,bscript,low_mem)
{
	result.low_mem = low_mem;
	result.sample = [];
	result.par_sample = [];
	result.hash_ref = new Hash(); 
	result.hash_all_ind = new Hash();
	result.all_ind_list = [];
	
	let alg = details.algorithm.value;
	
	if(alg == "PAS-MCMC" || alg == "ABC-SMC") result.generation = [];
	
	result.diagnostics = [];
	result.diagnostics_on = false;
	
	result.state_memory = 0;               // Keeps track of state memory
	result.param_memory = 0;               // Keeps track of parameter memory
	
	result.tl_store=[];                    // Stores timelines
	result.hash_tl = new Hash();           // Hash table for timelines
	result.hash_tl.create_ran();

	result.siminf = siminf;

	result.bscript = bscript;
	
	result.details = copy(details);
	
	result.species = copy(model.species);

	extract_processing_info(result);

	global_comp_trans_init(result.species);

	marg_plot_setup(result);

	average_init(result);

	result.param = copy(model.param);

	set_par_output(result.param,details.param_output_max,result.siminf);

	create_param_const(result,siminf);            // Creates constant values for non-variable parameters 

	set_genetic_data(result);
	
	if(siminf == "inf") set_ppc_checkbox(model);
}


/// Extracts information about which version of BICI processes and time
function extract_processing_info(result)
{
	result.version_proc = "";
	result.time_proc = "";
	for(let i = 0; i < result.bscript.length; i++){
		let bsc = result.bscript[i];
		if(bsc.type == "comment"){
			if(begin_str(bsc.te,"# PROCESSED USING")){
				let st = bsc.te.substr(17);
				let spl = st.split("-----");
				result.version_proc = spl[0].trim();
				if(spl.length > 1){
					result.time_proc = spl[1].trim();
				}
				return;
			}
		}
	}
}


/// Sets whether a parameter is output or not
function set_par_output(param,max,siminf)
{
	for(let th = 0; th < param.length; th++){
		let par = param[th];
		par.output = false;
		if(siminf == "inf" && par.prior_const_on == true){
			if(param_num_element(par) < max) par.output = true;
		}
		else{
			if(par.variety == "const"){
				if(param_num_element(par) < max) par.output = true;
			}
			if(par.derive){
				par.output = true;
			}
		}
	}
}


/// Deletes results (because memory has run out
function delete_results(result)
{
	delete result.sample;
	delete result.par_sample;
	delete result.tl_store;
	delete result.hash_tl;
	delete result.hash_ref;
	result.on = false;
}


/// Sets potential checkboxes for ppc
function set_ppc_checkbox(param)
{
	let check_box_list = [];
	for(let th = 0; th < model.param.length; th++){
		let par = model.param[th];
		
		if(par.variety == "dist"){
			let name = remove_eq_quote(par.full_name);
			if(find(check_box_list,"name",name) == undefined){		
				check_box_list.push({name:name, name_simp:par.name, checkb:{check:false, param:true}});
			}
		}
	}

	for(let p = 0; p < model.species.length; p++){
		let sp = model.species[p];
		for(let j = 0; j < sp.ind_eff_group.length; j++){
			let ieg = sp.ind_eff_group[j];
			let name = "";
			for(let k = 0; k < ieg.ie_list.length; k++){
				if(k != 0) name += "-";
				name += ieg.ie_list[k].name;
			}
			
			if(find(check_box_list,"name",name) == undefined){
				check_box_list.push({name:name, name_simp:name, checkb:{check:false, param:true}});
			}
		}
	}

	// Makes use of the resample 
	let resample = model.ppc_details.resample;
	if(resample){
		for(let k = 0; k < resample.length; k++){
			let na = resample[k];
			let j = find(check_box_list,"name_simp",na);
			if(j == undefined) alert_import("In resample could not find '"+na+"'",model.ppc_details.line);
			else check_box_list[k].checkb.check = true;
		}
	}
	
	model.ppc_details.check_box_list = check_box_list;
}


/// If there is genetic data then the table elements are put into result
function set_genetic_data(result)
{
	if(result.siminf == "inf"){
		for(let p = 0; p < result.species.length; p++){
			let source = get_source("inf",p);
			for(let i = 0; i < source.length; i++){
				let is = source[i];
				switch(is.type){
				case "Genetic":				
					result.genetic_data = copy(is.table.ele);
					break;
					
				case "WAIFW":
					result.waifw_data = copy(is.table.ele);
					break;
				}
			}
		}
	}
}


/// Creates constant values for non-variable parameters 
function create_param_const(result,siminf)
{
	// For simulation removes parameter associated with observation process
	if(siminf == "sim"){ 
		let th = 0;
		while(th < result.param.length){
			let par = result.param[th];
			if(param_needed(par,"sim") || par.derive){
				th++;
			}
			else result.param.splice(th,1);
		}
	}
}


/// Sends an error that the sample could not be loaded
function alert_sample(warn,code)
{
	if(isNaN(code)) alert_import(warn+" ERROR: "+code+INTERNAL_ERROR);
	else alert_import(warn+" CODE: "+code+INTERNAL_ERROR);
}


/// Sends an error that the sample could not be loaded
function alert_param_sample(warn,code)
{
	alert_import(warn+" CODE: "+code+INTERNAL_ERROR);
}


/// Comma splits text but allows for quotation marks
function comma_split(te)
{
	let vec = [];
	vec[0] = "";
	let quote = 0;
	let num = 0;
	for(let i = 0; i < te.length; i++){
		let cha = te.substr(i,1);
		switch(cha){
		case ',': 
			if(quote == 0){ num++; vec[num] = "";}
			else vec[num] += cha;
			break;
			
		case '"': 
			quote = 1-quote;
			break;
			
		default: 
			vec[num] += cha;
			break;
		}
	}

	return vec;
}


/// Calculate the burn-in time
function calculate_burnin(result,source)
{
	let alg = source.plot_filter.details.algorithm.value;
	if(alg != "DA-MCMC" && alg != "PAS-MCMC"){ source.burnin = 0; return;}
	
	// Parameter burnin
	let cha = result.chains;
	let samp_max = [];
	for(let ch = 0; ch < cha.length; ch++) samp_max[ch] = 0;
	
	for(let i = 0; i < result.par_sample.length; i++){
		let samp = result.par_sample[i];
		let ch = find_in(cha,samp.chain);
		if(ch == undefined) error("Should not be undefined");
		if(samp.num > samp_max[ch]) samp_max[ch] = samp.num;
	}
	
	let max = 0; for(let ch = 0; ch < cha.length; ch++) if(samp_max[ch] > max) max = samp_max[ch];
	source.samp_max = max+1;
	source.burnin = Math.floor(source.burnin_factor*source.samp_max);
}


/// Gets parameter value from line in the file
function get_param_value(i,source,lines,result,warn,mode)
{
	let param = result.param;
	
	let ist = i;
	
	let spl = comma_split(lines[i]);
	let name = remove_quote(spl[0].replace(/->/g,"→"));
	//name = remove_escape_char(name);

	let th = find(result.param,"name",name);
	if(th == undefined){
		if(begin_str(name,"basic")){
			i++;
			while(i < lines.length && lines[i] != "" && !begin_str(lines[i],'"')) i++;
			return i-1;
		}
		alert_sample(warn,13);
	}
	
	let par = result.param[th];
	
	let der_time_var = false;
	if(par.time_dep == true && mode == "derive"){
		der_time_var = true;
	}

	if(der_time_var) par.dep.pop();
			
	let value;
	switch(spl.length){
	case 1:                                          // Set 	
		{		
			let list = par_find_list(par);	
			
			value = par_find_template(list,par.ndep_cont);
				
			if(is_symmetric(par)){  // Loads covariance matrix
				i++;
				let spl_head = comma_split(lines[i]);
				let pli = par.list[0];
				
				let L = list[0].length; 
				if(spl_head.length != L) alert_sample(warn,150);
				for(let ii = 0; ii < L; ii++){
					if(spl_head[ii] != pli[ii]) alert_sample(warn,151);
				}

				for(let jj = 0; jj < L; jj++){
					i++;
					let row = comma_split(lines[i]);
					if(row.length != L) alert_sample(warn,152);
					for(let ii = 0; ii < L; ii++){
						let val = row[ii];
						if(ii < jj){
							if(val != ".") alert_sample(warn,153);
						}
						else{
							if(isNaN(val)) alert_sample(warn,154);
							val = Number(val);
							let index=[]; index[0] = jj; index[1] = ii;
							
							set_element(value,index,val);		
						}
					}
				}
			}
			else{
				par.list = list;
				
				let dep = par.dep;
				
				let ndep = par.dep.length;
				
				let hash_dep=[];
				for(let d = 0; d < ndep; d++){
					hash_dep[d] = new Hash();	
					for(let k = 0; k < list[d].length; k++){
						hash_dep[d].add(list[d][k],k);
					}
				}
				
				i++;
				let spl_head = comma_split(lines[i]);
			
				if(spl_head.length != ndep+1){
					alert_sample(warn,14);
				}
				
				for(let d = 0; d < ndep; d++){
					if(remove_prime(dep[d]) != remove_prime(spl_head[d])){
						alert_sample(warn,15); 
					}
				}

				if(spl_head[ndep] != "Value") alert_sample(warn,16); 
				
				i++;
				while(true){
					let li = lines[i];
					if(begin_str(li,"\"")) break;
					
					let spl_row = li.split(",");
					if(spl_row.length != ndep+1) break;
					
					let index=[];
					for(let d = 0; d < ndep; d++){
						let k = hash_dep[d].find(spl_row[d]);
						if(k == undefined) alert_sample(warn,18);
						index.push(k);
					}
					let val = spl_row[ndep];
					
					if(der_time_var){
						if(mode == "derive") val = split_compact(val);
						else val = split_spline(val);
					}
					else{
						if(isNaN(val)) alert_sample(warn,100);
						val = Number(val);
					}

					set_element(value,index,val);		
					i++;
				}
				i--;
			}
		}
		break;
		
	case 2:                                          // Directly set parameter value (univariate)
		value = spl[1];
		
		if(der_time_var){
			if(mode == "derive") value = split_compact(value);
			else value = split_spline(value);
		}
		else{
			value = Number(value);
			if(isNaN(value)) alert_sample(warn,19);
		}
		break;
		
	default: alert_sample(warn,20); return;
	}
	
	if(der_time_var){
		par.dep.push("t");
		let tp = get_time_points(result.details);
		tp.pop();
		par.spline.knot = tp;
		
		let list = par_find_list(par);
		
		par.list = list;
		//par.co_list = generate_co_list(list);
	}
	
	/*
	if(par.list != undefined){
		if(is_symmetric(par) != true){
			let co_list = generate_co_list(par.list);
			for(let j = 0; j < co_list.length; j++){
				if(get_element(value,co_list[j].index) == undefined) alert_sample(warn,101);
			}
		}
	}
	*/
	
	source.param[th] = value;
	
	return i;
}
	

/// Splits text "1|3.." into a numeric vector
function split_spline(val)
{
	val = val.split("|");
	for(let k = 0; k < val.length; k++){
		if(isNaN(val[k])) alert_sample(warn,101);
		val[k] = Number(val[k]);
	}
	return val;		
}


/// Splits text "1|3*2|.." into a numeric vector (used for d
function split_compact(val)
{
	val = val.split("|");
	let num=[];
	for(let k = 0; k < val.length; k++){
		let spl = val[k].split("*");
		let nu = Number(spl[0]);
		if(isNaN(nu)) alert_sample("There was a problem loading",101);
	
		switch(spl.length){
		case 1:
			num.push(nu);
			break;
		
		case 2:
			{
				let times = Number(spl[1]);
				if(isNaN(times)) alert_sample(warn,101);
				for(let i = 0; i < times; i++) num.push(nu);
			}
			break;
			
		default:
			if(isNaN(times)) alert_sample(warn,101);
			break;
		}
	}
	return num;		
}


/// Updates the global compartment based on a classification compartment being set to a given value
function update_c_comp(sp,c,cl,c_comp)
{
	let cco = sp.comp_gl[c].cla_comp[cl];
	let cnew = c +(c_comp - cco)*sp.comp_mult[cl];
	return cnew;
}


/// Generates quantities that get used in population and transition plotting
function generate_marg_plot(result,sample)
{
	if(result.sample.length == 1){ // Stores state in case needed for simulation
		if(result.siminf == "sim") result.sim_state = copy(result.average);
	}

	let timepoint = result.timepoint;
	let T = timepoint.length-1;
		
	let dt = result.details.timestep;
	let t_start = timepoint[0];
	
	let average = result.average;
	
	for(let p = 0; p < sample.species.length; p++){
		let sp = result.species[p];
		let mp = sp.marg_plot;
		let cconv = mp.cgl_marg_conv;
		let tconv = mp.trgl_marg_conv;
		let NT = mp.tra_marg.length;
		let N = mp.N;
		
		let ssp = sample.species[p];
		
		let avsp = average.species[p];
		
		let cpop_init_av = avsp.cpop_init;	
		let transnum_av = avsp.transnum;
		
		let cpop=[];
		
		// This generates cpop_init for marginal set
		let cpop_init = [];
		for(let c = 0; c < N; c++) cpop_init[c] = 0;
				
		let transnum=[];
		for(let k = 0; k < NT; k++){
			transnum[k] = [];
			for(let ti = 0; ti < T; ti++) transnum[k][ti] = 0;
		}
	
		let dpop_list = ssp.dpop_list;
		
		switch(ssp.type){
		case "Individual":
			{ // Sets up cpop_init
				
				for(let i = 0; i < ssp.individual.length; i++){
					let ind = ssp.individual[i];
					let c = ind.cinit; 
					if(c != OUT && c != SOURCE){
						if(c < 0 || c >= sp.comp_gl.length) error("Out of range"+c);
						
						cpop_init_av[c]++;
						cpop_init[cconv[c]]++;
					}
					if(ind.ev.length > 0){
						let eve = ind.ev[0];
						if(eve.t == t_start && eve.type == EV_ENTER){
							c = eve.c;
							cpop_init_av[c]++;
							cpop_init[cconv[c]]++;
						}
					}
				}
			}
			
			{ // Sets up transnum		
				for(let i = 0; i < ssp.individual.length; i++){
					let ind = ssp.individual[i];
					
					let c = ind.cinit;
					
					for(let e = 0; e < ind.ev.length; e++){
						let ev = ind.ev[e];
						let t = ev.t;
					
						let ti = Math.floor(ALMOST_ONE*(t-t_start)/dt);
						if(ti < 0 || ti >= T) error("Out of range");
					
						switch(ev.type){
						case EV_TRANS:
							{
								let k = ev.trg;
								let tra = sp.tra_gl[k];
								if(tra.i != c) error("c is not consistent");
								c = tra.f;
								
								if(transnum_av[k] == undefined) transnum_av[k]=[];
								if(transnum_av[k][ti] == undefined) transnum_av[k][ti] = 1;
								else transnum_av[k][ti]++;
								
								transnum[tconv[k]][ti]++;
							}
							break;
							
						case EV_ENTER:
							if(ev.t != t_start){
								if(dpop_list[ti] == undefined) dpop_list[ti]=[];
								dpop_list[ti].push({c:ev.c,val:1});
							}
							if(c != OUT) error("Should be out");
							c = ev.c;
							break;
							
						case EV_LEAVE:
							if(e != ind.ev.length-1) error("Leave should be last event");
							if(dpop_list[ti] == undefined) dpop_list[ti]=[];
							dpop_list[ti].push({c:c,val:-1});
							break;
							
						case EV_MOVE:
							if(ev.ci != c) error("move c is not consistent");
							if(dpop_list[ti] == undefined) dpop_list[ti]=[];
							dpop_list[ti].push({c:ev.ci,val:-1});
							dpop_list[ti].push({c:ev.cf,val:1});
							c = ev.cf;
							break;
							
						default: error("event type not recognised:"+ev.type); break;
						}
					}
				}
			}
			break;
			
		case "Population": case "Determinisitic":
			{
				let ci = ssp.cpop_init;
				for(let c = 0; c < sp.comp_gl.length; c++){
					let val = ci[c];
					cpop_init[cconv[c]] += val;
					cpop_init_av[c] += val;
				}
			
				for(let k = 0; k < sp.tra_gl.length; k++){  // Marginalises		
					let tn = transnum[tconv[k]];
					let tn2 = ssp.transnum[k];
					if(transnum_av[k] == undefined){
						transnum_av[k]=[];
						let ta = transnum_av[k];
						for(let t = 0; t < T; t++) ta[t] = 0; 
					}
					
					let tnav = transnum_av[k];
					for(let ti = 0; ti < T; ti++){
						let val = tn2[ti]; 
						tn[ti] += val;
						tnav[ti] += val;
					}
				}
			}
			
			delete ssp.cpop_init;
			delete ssp.transnum;
			break;
		}
		
		
		{  // Creates variation in compartments
			for(let c = 0; c < N; c++){
				cpop[c]=[];
				cpop[c].push(cpop_init[c]);
			}
		
			for(let ti = 0; ti < T; ti++){
				let cp=[];
				for(let c = 0; c < N; c++){
					cp[c] = cpop[c][ti];
				}
				
				let dpl = dpop_list[ti];
				if(dpl != undefined){
					for(let k = 0; k < dpl.length; k++){
						let dp = dpl[k];
						cp[cconv[dp.c]] += dp.val;
					}
				}
				
				for(let j = 0; j < NT; j++){
					let num = transnum[j][ti];
					if(num != 0){
						let tra = mp.tra_marg[j];
						let i = tra.i, f = tra.f;
						if(i != SOURCE) cp[i] -= num;
						if(f != SINK) cp[f] += num;
					}
				}
				
				for(let c = 0; c < N; c++) cpop[c].push(cp[c]);
			}
		}
	
		ssp.marg_plot = { cpop_init:cpop_init, transnum:transnum, cpop:cpop, dpop_list:dpop_list};
	}
	
	average.numav++;
}


/// Reconstructs timelines from timeline references 
function reconstruct_timeline_vec(vec,result)
{
	let tl_store = result.tl_store;

	let mat=[]
	for(let i = 0; i < vec.length; i++){
		mat.push(reconstruct_timeline(vec[i],result));
	}
	
	return mat;
}


/// Reconstructs a single timeline
function reconstruct_timeline(ref,result)
{
 	let tl = result.tl_store[ref];
	let v = tl.v, n = tl.n;
	let vec=[];
	for(let i = 0; i < v.length; i++){
		let va = v[i], num = n[i];
		for(let k = 0; k < num; k++) vec.push(va);
	}
	return vec;
}


/// Adds a compactified timeline onto an existing vector
function add_tl(vec,ref,result,op)
{
	let tl = result.tl_store[ref];
	let v = tl.v, n = tl.n;

	let j = 0;
	for(let i = 0; i < v.length; i++){
		let va = v[i], num = n[i];
		if(op){ if(op == "positive" && va < 0) va = 0;}
		for(let k = 0; k < num; k++){ vec[j] += va; j++;}
	}
	if(j != vec.length) error("vec not right length");
}


/// Gets a value from a timeline at a given time point
function get_val_tl(ti,ref,result,op)
{
	let tl = result.tl_store[ref];
	let v = tl.v, n = tl.n;

	let i = 0;
	let ti_sum = 0;
	while(i < v.length && ti_sum+n[i] < ti){
		ti_sum += n[i];
		i++;
	}
	if(i == v.length) error("Problem with get val ti");
	
	let va = v[i];
	if(op){ if(op == "positive" && va < 0) va = 0;}
	
	return va;
}


/// Adds a time vector to the timeline
function get_timeline(vec,result)
{
	// First compatfies 
	let comp=[];
	let val=vec[0], num=1;
	let v=[], n=[];
	for(let i = 1; i < vec.length; i++){
		let va = vec[i];
		if(va != val){ 
			v.push(val); n.push(num);
			val = va; num = 1;
		}
		else num++;
	}
	v.push(val); n.push(num);
	
	return get_timeline2(v,n,result);
}



function get_timeline2(v,n,result)
{
	// Looks in hash table	
	let hash_tl = result.hash_tl;
	let tl_store = result.tl_store;
	
	let H = hash_tl.create_H(v,n);
	
	let j = hash_tl.find(H);
	if(j != undefined){
		let tl = tl_store[j];
		if(!equal_vec(tl.v,v)){ j = undefined; error("ERROR vec not equal1");}
		if(!equal_vec(tl.n,n)){ j = undefined; error("ERROR vec not equal2");}
	}
	else{
		j = tl_store.length;
		let tls = {v:v, n:n};
		tl_store.push(tls);
	
		result.state_memory += obj_memory(tls);
		if(result.state_memory > mem_state_sample_max*bytes_in_GB) out_of_state_memory(result);
	
		hash_tl.add(H,j);
	}

	return j;
}


/*
/// Generates cpop using global transitions specified in transnum
function generate_cpop_from_transnum(result,sample)
{
	let T = result.timepoint.length-1;
	
	for(let p = 0; p < sample.species.length; p++){
		let sp = result.species[p];
		let ssp = sample.species[p];

		let dpop_list = ssp.dpop_list;
		
		if(true){   // This is a faster way to do the same thing
			let tr_list=[], va_list=[];
			for(let ti = 0; ti < T; ti++){
				tr_list[ti]=[]; va_list[ti]=[];
			}
			
			let trans = ssp.transnum_tl;
			for(let tr = 0; tr < trans.length; tr++){
				let tl = result.tl_store[trans[tr]];
				let v = tl.v, n = tl.n;
				
				let ti = 0;
				for(let j = 0; j < v.length; j++){
					let va = v[j], num = n[j];
					if(va == 0) ti += num;
					else{
						for(let k = 0; k < num; k++){
							tr_list[ti].push(tr);
							va_list[ti].push(va);
							ti++;
						}
					}
				}
			}
			
			let ncomp = sp.comp_gl.length;
			
			let cpop=[];
			let cp=[];
			for(let c = 0; c < ncomp; c++){
				cpop[c]=[];
				cp[c] = ssp.cpop_init[c];
				cpop[c].push(cp[c]);
			}
			
			let comp_vec=[];
			let cfl=[];
			for(let c = 0; c < ncomp; c++){
				comp_vec[c] = {n:[], v:[], val:ssp.cpop_init[c], ti:-1};
				cfl[c] = false;
			}
				
			for(let ti = 0; ti < T; ti++){
				let dpl = dpop_list[ti];
				for(let k = 0; k < dpl.length; k++){
					let dp = dpl[k];
					cp[dp.c] += dp.val;
				}
				
				let clist=[];
				for(let k = 0; k < tr_list[ti].length; k++){
					let tra = sp.tra_gl[tr_list[ti][k]];
					let num = va_list[ti][k];
					let i = tra.i, f = tra.f;
					if(i != SOURCE){
						cp[i] -= num;
						if(cfl[i] == false){ cfl[i] = true; clist.push(i);}
					}
					if(f != SINK){
						cp[f] += num;
						if(cfl[f] == false){ cfl[f] = true; clist.push(f);}
					}
				}
				
				for(let k = 0; k < clist.length; k++){
					let c = clist[k];
					cfl[c] = false;
					let val = cp[c];
					let cv = comp_vec[c];
					if(cv.val != val){
						cv.v.push(cv.val); cv.n.push(ti-cv.ti);
						cv.val = val;
						cv.ti = ti;
					}
				}
				
				for(let c = 0; c < ncomp; c++) cpop[c].push(cp[c]);
			}
		
			// End time point
			for(let c = 0; c < ncomp; c++){
				let cv = comp_vec[c];
				let tii = cv.ti;
				if(tii < T){
					cv.v.push(cv.val); cv.n.push(T-tii);
				}
			}
			
			if(false){ // Used for checking
				for(let c = 0; c < ncomp; c++){
					let vec = cpop[c];
					
					let val=vec[0], num=1;
					let v=[], n=[];
					for(let i = 1; i < vec.length; i++){
						let va = vec[i];
						if(va != val){ 
							v.push(val); n.push(num);
							val = va; num = 1;
						}
						else num++;
					}
					v.push(val); n.push(num);
				
					let cv = comp_vec[c];
				
					if(!equal_vec(v,cv.v)) prr("not equal v");
					if(!equal_vec(n,cv.n)) prr("not equal n");
				}
			}
			
			ssp.cpop_tl=[];
			for(let c = 0; c < ncomp; c++){
				let cv = comp_vec[c];
				ssp.cpop_tl[c] = get_timeline2(cv.v,cv.n,result);
			}
		}
		else{
			let transnum = reconstruct_timeline_vec(ssp.transnum_tl,result);
	
			let cpop=[];
			for(let c = 0; c < sp.comp_gl.length; c++){
				cpop[c]=[];
				cpop[c].push(ssp.cpop_init[c]);
			}

			for(let ti = 0; ti < result.timepoint.length-1; ti++){
				let cp=[];
				for(let c = 0; c < sp.comp_gl.length; c++){
					cp[c] = cpop[c][ti];
				}
				
				let dpl = dpop_list[ti];
				for(let k = 0; k < dpl.length; k++){
					let dp = dpl[k];
					cp[dp.c] += dp.val;
				}
					
				for(let j = 0; j < sp.tra_gl.length; j++){
					let tra = sp.tra_gl[j];
					let num = transnum[j][ti];
					let i = tra.i, f = tra.f;
					if(i != SOURCE) cp[i] -= num;
					if(f != SINK) cp[f] += num;
				}
				
				for(let c = 0; c < sp.comp_gl.length; c++) cpop[c].push(cp[c]);
			}
		
			ssp.cpop_tl=[];
			for(let c = 0; c < sp.comp_gl.length; c++){
				ssp.cpop_tl[c] = get_timeline(cpop[c],result);
			}
		}
	}
}
*/


/// Initialises global compartments and transitions
function global_comp_trans_init(species)
{
	for(let p = 0; p < species.length; p++){
		let sp = species[p];
		let inf_cl = find(sp.cla,"name",sp.infection_cl.te);
		
		sp.comp_mult=[];
		
		let N = 1;                                     // Works out global conversion
		for(let cl = 0; cl < sp.ncla; cl++){
			sp.comp_mult.push(N);
			N *= sp.cla[cl].comp.length;
		}
		
		sp.N = N;
	
		sp.comp_gl = [];                               // Constructs global compartments
		
		for(let c = 0; c < N; c++){                
			let co = {cla_comp:[], tra_gl:[]};
			
			let na = "";
			for(let cl = 0; cl < sp.ncla; cl++){
				let claa = sp.cla[cl];
				let cc = Math.floor(c/sp.comp_mult[cl])%claa.comp.length;
				co.cla_comp.push(cc);

				if(na != "") na += "|";
				na += claa.comp[cc].name;
				
				if(cl == inf_cl && claa.comp[cc].infected.check == true){
					co.infected = true;
				}
			}
			co.name = na;
				
			sp.comp_gl.push(co);
		}

		sp.tra_gl = [];
		for(let cl = 0; cl < sp.ncla; cl++){           // Constructs global transitions
			let cla = sp.cla[cl];
			for(let j = 0; j < cla.ntra; j++){
				let tr = cla.tra[j];

				for(let c = 0; c < N; c++){
					let co = sp.comp_gl[c];		

					let cc = co.cla_comp[cl];
					let ii, ff;

					if(tr.i == SOURCE){
						if(tr.f == cc){ ii = SOURCE; ff = c;}
					}
					else{
						if(tr.f == SINK){
							if(tr.i == cc){ ii = c; ff = SINK;}
						}
						else{
							if(tr.i == cc){
								let dif = Number(tr.f) - Number(tr.i);
								ii = c; ff = c + dif*sp.comp_mult[cl];
							}
						}
					}

					if(ii != undefined){
						if(ii != SOURCE && ii != SINK){
							sp.comp_gl[ii].tra_gl.push({name:tr.name.replace(/→/g,"->"), num:sp.tra_gl.length});
						}
						
						let name = "";
						for(let cl2 = 0; cl2 < sp.ncla; cl2++){
							let claa2 = sp.cla[cl2];
							if(name != "") name += "|";
							if(cl2 == cl) name += tr.name;
							else name += claa2.comp[co.cla_comp[cl2]].name;
						}
			
						sp.tra_gl.push({name:name, cl:cl, tr:j, i:ii, f:ff});
					}
				}
			}
		}
	}
}


/// Works out the variety of plot based on the view type
function plot_variety(view)
{
	switch(view){
	case "Grid": return "Grid plot";
	case "Graph": case "Graph (all)": case "Graph (split)": 
	case "Graph (lines)": case "Graph (CI)": case "Data": return "Line plot";
	case "Scatter": return "Scatter plot";
	case "Compartment": return "Comp plot";
	case "Density": return "Density plot";
	case "Individual": return "Individual plot";
	case "TransTree": return "TransTree plot";
	case "PhyloTree": return "PhyloTree plot";
	case "Histogram": return "Histogram plot";
	case "HistoAnim": return "HistoAnim plot";
	case "Matrix": return "Matrix plot";
	case "MatrixAnim": return "MatrixAnim plot";
	case "CompMatrix": return "CompMatrix plot";
	case "CompMatrixAnim": return "CompMatrixAnim plot";
	case "CompVector": return "CompVector plot";
	case "Stat Table": return "Stat table plot";
	case "No Graph": return "No graph plot";
	default: error("Error variety:"+view); break;
	}
}


/// Initialise plot filters
function initialise_plot_filters_setup(result,source)
{	
	if(result.low_mem) source.run_warning.push("Due to a lack of memory this is loaded in 'low memory mode'");
		
	source.on = true;
	source.plot_filter = {};
	let rpf = source.plot_filter;
	
	rpf.siminf = result.siminf;
	rpf.details = result.details;
	
	rpf.time_proc = result.time_proc;
	rpf.version_proc = result.version_proc;
	
	rpf.diagnostics_on = result.diagnostics_on;
	rpf.diagnostics = result.diagnostics;
	
	rpf.species = [];
	for(let p = 0; p < result.species.length; p++){
		let sp = result.species[p];

		let pos_class = [];
		for(let cl = 0; cl < sp.ncla; cl++){
			pos_class.push({te:sp.cla[cl].name, siminf:rpf.siminf, p:p, cl:cl, check_filter:true});
		}

		let cla_red = [];
		for(let cl = 0; cl < sp.ncla; cl++){
			let claa = sp.cla[cl];
			
			cla_red[cl] = { name:claa.name, index:claa.index};
			if(claa.ncomp > COMP_FILTER_MAX) cla_red[cl].comp_too_large = true;
			else{ 
				cla_red[cl].hash_comp = claa.hash_comp; 
				cla_red[cl].comp = claa.comp; 
				cla_red[cl].ncomp = claa.ncomp;
			} 
		
			if(claa.ntra > TRANS_FILTER_MAX) cla_red[cl].tra_too_large = true;
			else{ cla_red[cl].tra = claa.tra; cla_red[cl].ntra = claa.ntra;} 

			let list=[];
			for(let tr = 0; tr < claa.tra.length; tr++){
				list.push({name: claa.tra[tr].name});
			}
			cla_red[cl].sel = {radio:{value:0, param:false}, list:list};
		}
		
		let ind_eff_group_red = [];
		for(let i = 0; i < sp.ind_eff_group.length; i++){
			let ieg = sp.ind_eff_group[i];
			ind_eff_group_red.push({ie_list:ieg.ie_list, name:ieg.name});
		}

		rpf.species[p] = { sel_class:copy(pos_class[0]), pos_class:pos_class, cla:cla_red, ncla:sp.ncla, name:sp.name, type:sp.type, trans_tree:sp.trans_tree, filter:[], cl_marg:sp.marg_plot.cl_marg, ind_eff_group:ind_eff_group_red};
		
		let rpf2 = rpf.species[p];
		
		if(rpf.siminf == "sim"){ // Sets up selection for test and cull
			let pos_test_and_cull=[];
			let source = get_source(rpf.siminf,p);
			for(let i = 0; i < source.length; i++){
				let ss = source[i];
				if(ss.type == "Test-and-cull"){
					pos_test_and_cull.push({te:ss.name, i:i});
				}
			}
			if(pos_test_and_cull.length > 0){
				rpf2.pos_test_and_cull = pos_test_and_cull;
				rpf2.sel_test_and_cull = copy(pos_test_and_cull[0]);
			}
		}
		
		if(rpf.siminf == "sim"){  // This store initial istribution such that it can be "generated" data
			let msp = model.species[p];
			for(let j = 0; j < sp.sim_source.length; j++){
				let so = sp.sim_source[j];
				if(so.type == "Init. Pop."){
					if(so.spec.radio_dist.value == "Dist") rpf2.init_dist = so;	
				}
			}
		}
	
		switch(rpf.siminf){
		case "sim": rpf.species[p].gen_source=[]; break;
		case "inf": rpf.species[p].ppc_source=[]; break;
		}	
	}
}


/// Initialises filters used to plot the results
function initialise_plot_filters(result,source)
{
	let rpf = source.plot_filter;

	rpf.low_mem = result.low_mem;
	
	// Initialises distribution plots
	let pos_bin = [];
	pos_bin.push({te:10}); pos_bin.push({te:20}); pos_bin.push({te:50}); 
	pos_bin.push({te:100}); pos_bin.push({te:200}); pos_bin.push({te:500});
		
	let pos_h = [];
	pos_h.push({te:0.01}); pos_h.push({te:0.02}); pos_h.push({te:0.05}); 
	pos_h.push({te:0.1}); pos_h.push({te:0.2}); pos_h.push({te:0.5});
	
	rpf.dist_settings = { show_mean:{check:true}, show_prior:{check:true}, radio:{value:"kde"}, sel_h:{te:0.05}, pos_h:pos_h, sel_bin:{te:50}, pos_bin:pos_bin};
	
	rpf.sim_val = {check:true};
	
	{
		let ch = true; if(result.siminf == "sim") ch = false;
		rpf.scatter_settings = {show_eb:{check:ch}};
		
		rpf.scatter_ie_settings = {show_eb:{check:false}};
	}
	
	// Possibilities for chains 
	result.chains = find_chains(result);
	rpf.pos_chain = [];
	rpf.pos_chain.push({te:"All", i:"All"});
	if(result.chains.length > 1){
		for(let i = 0; i < result.chains.length; i++){
			rpf.pos_chain.push({te:result.chains[i], i:i});
		}
	}	
	rpf.sel_chain = copy(rpf.pos_chain[0]);	

	// Possibilities for viewing diagnostic information
	if(result.chains.length > 0){
		rpf.pos_diag_chain = [];
		for(let i = 0; i < result.chains.length; i++){
			rpf.pos_diag_chain.push({te:"Chain "+result.chains[i], i:i});
		}
		rpf.sel_diag_chain = copy(rpf.pos_diag_chain[0]);	
	}
	
	// Possibilities for chain distribution 
	rpf.pos_distchain = [];
	rpf.pos_distchain.push({te:"Combine", i:"Combine"});
	if(result.chains.length > 1){
		rpf.pos_distchain.push({te:"All", i:"All"});
		for(let i = 0; i < result.chains.length; i++){
			rpf.pos_distchain.push({te:"Chain "+result.chains[i], i:i});
		}
	}	
	rpf.sel_distchain = copy(rpf.pos_distchain[0]);	
	
	// Possibilies for parameter view
	let pres = get_pos_paramview(result);
	rpf.pos_paramview = pres.ppv;

	if(rpf.pos_paramview.length > 0){
		rpf.sel_paramview = copy(rpf.pos_paramview[0]);
	}
	
	rpf.pos_genview = pres.pgv;
	if(rpf.pos_genview.length > 0){
		rpf.sel_genview = copy(rpf.pos_genview[0]);
	}
	
	// Possiblities for parameter checkbox
	rpf.param_check = get_param_check(result);
	
	// Sets up radio button for axes 
	rpf.xaxis_radio = get_tot_param_radio(result);
	rpf.yaxis_radio = get_tot_param_radio(result);
	
	// Ensures initial two variables are not the same
	if(rpf.yaxis_radio.param_list.length > 0){
		if(rpf.yaxis_radio.radio.value+1 < rpf.yaxis_radio.param_list.length) rpf.yaxis_radio.radio.value++;
		else{
			let rad = rpf.yaxis_radio.param_list[rpf.yaxis_radio.radio.value];
			
			if(rad.list && rad.list.length > 0 && rad.radio.value+1 < rad.list.length){
				rad.radio.value++;
			}
		}
	}
	
	// Possibilies for individual view
	rpf.pos_indview = [];
	
	rpf.pos_indview.push({te:"Timeline"});
	
	{
		for(let p = 0; p < result.species.length; p++){
			if(result.species[p].trans_tree.check == true){
				rpf.pos_indview.push({te:"Trans. Tree"});
				break;
			}
		}
	}
	
	{
		if(result.sample.length > 0){
			let sa = result.sample[0];
			if(sa.phytree){ 				
				rpf.pos_indview.push({te:"Phylo. Tree"});
			}
		}
	}
	
	{
		rpf.sel_ie_view = [];
		
		rpf.sel_ie_data_view = [];
		
		let dist_fl = false;
		let scat_fl = false;
		let so_fl = false;
			
		for(let p = 0; p < result.species.length; p++){
			let list_ie = [];
			let list_data = [];
			let sp = result.species[p];
			
			let pos_ie_axis = [];
			
			if(sp.type == "Individual"){
				for(let j = 0; j < sp.ind_effect.length; j++){
					let name = "["+sp.ind_effect[j]+"]";
					list_ie.push({name:name});
					pos_ie_axis.push({te:name});	
					dist_fl = true;
				}
			}
			
			if(rpf.siminf == "inf" || rpf.siminf == "ppc"){
				let source = get_source("inf",p);
				for(let k = 0; k < source.length; k++){
					let so = source[k];
					if(so.type == "Ind. Eff."){
						list_data.push({name:"["+so.spec.drop.te+"]"});
						so_fl = true;
					}
				}
			}
			
			rpf.sel_ie_view.push({ radio:{value: 0}, list:list_ie});
			
			//let val = 1; if(val >= list_ie.length) val = 0;
			//rpf.sel_ie_view2.push({ radio:{value:val}, list:list_ie});
			
			rpf.sel_ie_data_view.push({ radio:{value: 0}, list:list_data});
		
			if(list_ie.length > 1) scat_fl = true;
	
			let rpf2 = rpf.species[p];
			
			rpf2.pos_ie_axis = pos_ie_axis;
			
			rpf2.sel_ie_xaxis = pos_ie_axis[0];
			
			let val = 1; if(val >= pos_ie_axis.length) val = 0;
			rpf2.sel_ie_yaxis = pos_ie_axis[val];
		}
		
		
		
		if(dist_fl == true || so_fl == true){
			rpf.pos_indview.push({te:"Ind. Eff."});
			
			// Possibilities for viewing individual effects
			rpf.pos_indeffview=[];
			if(so_fl) rpf.pos_indeffview.push({te:"Pred. Acc."});
			if(dist_fl){
				rpf.pos_indeffview.push({te:"Dist. (log)"});
				rpf.pos_indeffview.push({te:"Dist. (norm)"});
	
				if(scat_fl){
					rpf.pos_indeffview.push({te:"Scatter"});
				}
			}
			rpf.sel_indeffview = copy(rpf.pos_indeffview[0]);
		}
	}
					
	rpf.pos_indview.push({te:"Table"});

	{
		let ie_fl = false;
		for(let p = 0; p < result.species.length; p++){
			if(result.species[p].ind_eff_group.length > 0) ie_fl = true;
		}

		if(ie_fl){
			rpf.pos_indview.push({te:"Statistics"});
		}
	}
	
	{
		for(let p = 0; p < result.species.length; p++){
			if(result.species[p].trans_tree.check == true){
				rpf.pos_indview.push({te:"First Inf. Time"});
				rpf.pos_indview.push({te:"First Inf. Ind."});
				rpf.pos_indview.push({te:"First Inf. Comp."});
				break;
			}
		}
	}
	
	if(result.waifw_data != undefined){
		rpf.pos_indview.push({te:"Inf. Pred. Acc."});
	}
	
	rpf.sel_indview = copy(rpf.pos_indview[0]);
	
	// Colour filter 
	for(let p = 0; p < result.species.length; p++){
		let rpf2 = rpf.species[p];
		let sp = result.species[p];
		
		let col_filt = {cla_split:[], };
		for(let cl = 0; cl < sp.cla.length; cl++){
			let claa = sp.cla[cl];
			col_filt.cla_split.push({name:claa.name, checkb:{check:false}});
		}
		rpf2.col_filt = col_filt;
	}

	// Possiblities for time-step
	rpf.pos_timestep = get_possible_timestep(result.details);

	if(rpf.pos_timestep.length > 0){
		rpf.sel_timestep = copy(rpf.pos_timestep[0]);
	}
	
	/*
	// Possibilities for classification
	rpf.species = [];
	for(let p = 0; p < result.species.length; p++){
		let sp = result.species[p];
		
		let pos_class = [];
		for(let cl = 0; cl < sp.ncla; cl++){
			pos_class.push({te:sp.cla[cl].name, siminf:rpf.siminf, p:p, cl:cl, check_filter:true});
		}

		let cla_red = [];
		for(let cl = 0; cl < sp.ncla; cl++){
			let claa = sp.cla[cl];
			
			cla_red[cl] = { name:claa.name, index:claa.index};
			if(claa.ncomp > COMP_FILTER_MAX) cla_red[cl].comp_too_large = true;
			else{ cla_red[cl].comp = claa.comp; cla_red[cl].ncomp = claa.ncomp;} 
			
			if(claa.ntra > TRANS_FILTER_MAX) cla_red[cl].tra_too_large = true;
			else{ cla_red[cl].tra = claa.tra; cla_red[cl].ntra = claa.ntra;} 

			let list=[];
			for(let tr = 0; tr < claa.tra.length; tr++){
				list.push({name: claa.tra[tr].name});
			}
			cla_red[cl].sel = {radio:{value:0, param:false}, list:list};
		}
		
		rpf.species[p] = { sel_class:copy(pos_class[0]), pos_class:pos_class, cla:cla_red, ncla:sp.ncla, name:sp.name, type:sp.type, 	trans_tree:sp.trans_tree, filter:[]};
		
		switch(rpf.siminf){
		case "sim": rpf.species[p].gen_source=[]; break;
		case "inf": rpf.species[p].ppc_source=[]; break;
		}
	}
	*/
	
	// Possibilities for simulation 
	if(rpf.siminf == "sim"){
		let pos_sim = [];
		for(let i = 0; i < result.sample.length; i++){
			pos_sim.push({te:"Sim. "+result.sample[i].num, i:i});
		}
		rpf.sel_sim = copy(pos_sim[0]);
		rpf.pos_sim = pos_sim;
	}
	
	// Possibilities for sample
	let pos_sample = [];
	if(result.sample.length > 1) pos_sample.push({te:"All", i:"All"});
	for(let i = 0; i < result.sample.length; i++){
		let te=""; if(result.chains.length > 1) te = "[Chain "+result.sample[i].chain+"] ";
		te += result.sample[i].num;
		pos_sample.push({te:te, i:i});
	}
	
	if(pos_sample.length == 0) error("No samples");
	else rpf.sel_sample = copy(pos_sample[0]);
	rpf.pos_sample = pos_sample;

	// Possibilities for sample in different chains
	rpf.pos_sample_chain = [];
	rpf.sel_sample_chain = [];
	for(let ch = 0; ch < result.chains.length; ch++){
		rpf.pos_sample_chain[ch] = [];
		rpf.pos_sample_chain[ch].push({te:"All", i:"All"});
		for(let i = 0; i < result.sample.length; i++){
			if(result.sample[i].chain == result.chains[ch]){
				rpf.pos_sample_chain[ch].push({te:result.sample[i].num, i:i});
			}
		}
		
		rpf.sel_sample_chain[ch] = copy(rpf.pos_sample_chain[ch][0]);
	}
	
	// Possibilities for population and poptrans data
	let pos_popdata = [];
	let pos_poptransdata = [];
	if(result.siminf == "inf" || result.siminf == "ppc"){
		for(let p = 0; p < result.species.length; p++){
			let sp = result.species[p];
			
			let source = get_source("inf",p);
			for(let i = 0; i < source.length; i++){
				let so = source[i];
			
				switch(so.type){
				case "Population": case "Pop. Trans.": 
					{
						let desc_base = so.name;
						let filt = so.spec.filter;		
						
						/*
						if(so.type == "Population") desc_base = "Pop. "; 
						else{
							let spl = so.desc.split(" ");
							desc_base = spl[0]+" ";
						}		
						
						for(let cl = 0; cl < filt.cla.length; cl++){
							let claa = filt.cla[cl];
							switch(claa.radio.value){
							case "Comp":
								for(let c = 0; c < claa.comp.length; c++){
									if(claa.comp[c].check == true) desc_base += claa.comp[c].comp_name_store+" ";
								}
								break;
								
							case "ObsMod":
								for(let c = 0; c < claa.comp.length; c++){
									if(claa.comp[c].prob_eqn.te != "0") desc_base += claa.comp[c].comp_name_store+":"+claa.comp[c].prob_eqn.te+" ";
								}
								break;
							}
						}
						*/
						
						let strat = get_stratify_data(filt);
			
						for(let k = 0; k < strat.comb.length; k++){
							let ind = strat.comb[k].index;
							let desc = desc_base+" ";
							let strat_filt=[];
							for(let m = 0; m < ind.length; m++){
								if(m != 0) desc += ",";
								desc += strat.list[m][ind[m]];
								strat_filt[strat.cl_list[m]] = ind[m];
							}
						
							if(so.type == "Population") pos_popdata.push({te:desc, p:p, i:i, strat_filt:strat_filt});
							else pos_poptransdata.push({te:desc, p:p, i:i, strat_filt:strat_filt});
						}
					}
					break;
				}
			}
		}
	}			
	
	if(pos_popdata.length > 0) rpf.sel_popdata = copy(pos_popdata[0]);
	rpf.pos_popdata = pos_popdata;
	
	if(pos_poptransdata.length > 0) rpf.sel_poptransdata = copy(pos_poptransdata[0]);
	rpf.pos_poptransdata = pos_poptransdata;
	
	// Possibilities for viewing populations
	let pos_view = [];
	if(pos_sample.length == 1){
		pos_view.push({te:"Graph"});
	}
	else{
		pos_view.push({te:"Graph (CI)"});
		pos_view.push({te:"Graph (lines)"});	
	}
	
	rpf.slice_time = result.details.t_start;
	pos_view.push({te:"Slice"});
	pos_view.push({te:"Compartment"});
	pos_view.push({te:"Density"});
	if(pos_popdata.length > 0) pos_view.push({te:"Data"});
	
	for(let k = 0; k < pos_view.length; k++) pos_view[k].bub_off = true;

	rpf.sel_view = copy(pos_view[0]);
	rpf.pos_view = pos_view;
	
	// Possibilities for viewing disgnostics
	for(let p = 0; p < result.species.length; p++){
		let rpf2 = rpf.species[p];
		let sp = result.species[p];
	
		let pos_diag_view = [];
		if(sp.type != "Deterministic" && result.low_mem == false){
			pos_diag_view.push({te:"Trans. (exp.)"});	
			pos_diag_view.push({te:"Trans. (dist.)"});	
			pos_diag_view.push({te:"Trans. (bias)"});
			pos_diag_view.push({te:"Trans. (p-val.)"});
		}
		if(result.prop_diag_on) pos_diag_view.push({te:"Proposals"});
		
		rpf2.pos_diag_view = pos_diag_view;
		if(pos_diag_view.length > 0){
			rpf2.sel_diag_view = copy(pos_diag_view[0]);
		}
	}
	
	let pos_bias_view = [];
	pos_bias_view.push({te:"Histogram"});	
	//pos_bias_view.push({te:"Compartment"});	

	rpf.pos_bias_view = pos_bias_view;
	rpf.sel_bias_view = copy(pos_bias_view[0]);

	// Possibilities for viewing individual 
	
	let pos_ind_sel_view=[];
	pos_ind_sel_view.push({te:"Graph"});
	pos_ind_sel_view.push({te:"Compartment"});
	pos_ind_sel_view.push({te:"Density"});
	
	rpf.sel_ind_sel_view = copy(pos_ind_sel_view[0]);
	rpf.pos_ind_sel_view = pos_ind_sel_view;
	
	let tt_on = false;
	for(let p = 0; p < result.species.length; p++){
		let sp = result.species[p];
		if(sp.trans_tree.check == true) tt_on = true;
	}
	
	if(tt_on){
		let pos_ind_sel_tt_view=[];
		pos_ind_sel_tt_view.push({te:"Infector"});
		pos_ind_sel_tt_view.push({te:"Infectee"});
		
		rpf.sel_ind_sel_tt_view = copy(pos_ind_sel_tt_view[0]);
		rpf.pos_ind_sel_tt_view = pos_ind_sel_tt_view;
	}
	
	// Possibilities for viewing transitions
	let pos_trans_view = [];
	if(pos_sample.length == 1){
		pos_trans_view.push({te:"Graph"});
	}
	else{
		pos_trans_view.push({te:"Graph (CI)"});
		pos_trans_view.push({te:"Graph (lines)"});	
	}
	if(pos_poptransdata.length) pos_trans_view.push({te:"Data"});
	
	rpf.sel_trans_view = copy(pos_trans_view[0]);
	rpf.pos_trans_view = pos_trans_view;
	
	// Sets up sorting of individual effects
	for(let p = 0; p < result.species.length; p++){
		let sp = result.species[p];
		let pos = [];
	
		pos.push({te:"None"});
		if(sp.ind_effect){
			for(let i = 0; i < sp.ind_effect.length; i++){
				let ie = sp.ind_effect[i];
				pos.push({te:"["+ie+"] (high-low)", i:i, c:1});
				pos.push({te:"["+ie+"] (low-high)", i:i, c:-1});
			}	
		}

		rpf.species[p].pos_sort = pos;
		rpf.species[p].sel_sort = copy(pos[0]);
	}
	
	// Sets up potential groups of individuals
	
	for(let p = 0; p < result.species.length; p++){
		let pos = [];
		pos.push({te:"All"});
		let source = get_source("inf",p);
		
		for(let i = 0; i < source.length; i++){
			let is = source[i];
			if(is.type == "Ind. Group"){
				let ele = is.table.ele;
				let name_list = [];
				for(let j = 0; j < ele.length; j++){
					name_list.push(ele[j][0]);
				}
				pos.push({te:is.name, name_list:name_list});
			}
		}
		
		rpf.species[p].pos_indgroup = pos;
		rpf.species[p].sel_indgroup = copy(pos[0]);
	}

	source.burnin_factor = 0.2;
	if(rpf.details.burnin_frac){
		source.burnin_factor = Number(rpf.details.burnin_frac)/100;
	}
	
	calculate_burnin(result,source);
	
	source.ind_flag = false;

	if(find(result.species,"type","Individual") != undefined) source.ind_flag = true;
	
	source.species_name = [];
	for(let p = 0; p < result.species.length; p++) source.species_name.push(result.species[p].name);
	
	source.param = result.param;
}


/// Works out how data is stratified
function get_stratify_data(filt)
{
	let cl_list = [];
	let list = [];
	for(let cl = 0; cl < filt.cla.length; cl++){
		let fcl = filt.cla[cl];
		if(fcl.radio.value == "File"){
			cl_list.push(cl);
			let comp_list = [];
			
			for(let c = 0; c < fcl.comp.length; c++){
				comp_list.push(fcl.comp[c].comp_name_store);
			}
			list.push(comp_list);
		}
	}
	
	let comb = generate_co_list(list);

	return { cl_list:cl_list, comb:comb, list:list};
}


/// Gets possible views for a parameter
function get_par_pos_view(par,so)
{
	let pos_view = [];

	let name = par.full_name;
	
	if(par.spline && par.spline.on == true){ // Possible views for splines
		if(par.ndep_cont > 1){
			pos_view.push({te:"Graph (all)", title:"Spline profile "+name, type:"Timevary"});
			pos_view.push({te:"Graph (split)", title:"Spline profile "+name, type:"Timevary"});
		}
		else{
			pos_view.push({te:"Graph", title:"Spline profile "+name, type:"Timevary"});
		}
		
		let title = "Time variation in "+name;
		switch(par.ndep_cont){
		case 2:
			{
				let index = remove_prime(par.dep[0]);
				let pcl = find_p_cl_index(so,index);
				
				if(pcl != undefined){
					pos_view.push({te:"Compartment", title:title, type:"Timevary", p:pcl.p, cl:pcl.cl});
					pos_view.push({te:"Density", title:title, type:"Timevary", p:pcl.p, cl:pcl.cl});
					pos_view.push({te:"Histogram", title:title, type:"Timevary", p:pcl.p, cl:pcl.cl});
				}
			}
			break;
			
		case 3:
			{
				pos_view.push({te:"Matrix", title:title, type:"Timevary"});
				
				let index = remove_prime(par.dep[0]);
				if(index == remove_prime(par.dep[1])){
					let pcl = find_p_cl_index(so,index);
					if(pcl != undefined){
						pos_view.push({te:"Compartment", title:title, type:"Timevary", p:pcl.p, cl:pcl.cl});
					}
				}
			}
			break;
		}
	}
	else{
		if(par.ndep_cont == 1){                       // Possible views for vectors
			let title = "Vector "+name;
		
			pos_view.push({te:"Histogram", title:title, type:"Vector"});
		
			let index = remove_prime(par.dep[0]);
			let pcl = find_p_cl_index(so,index);
			if(pcl != undefined){
				pos_view.push({te:"Compartment", title:title, type:"Vector", p:pcl.p, cl:pcl.cl});
				pos_view.push({te:"Density", title:title, type:"Vector", p:pcl.p, cl:pcl.cl});
			}
		}
		
		if(par.ndep_cont == 2){                       // Possible views for matrices
			let title = "Matrix "+name;
			
			pos_view.push({te:"Matrix", title:title, type:"Matrix"});
		
			let index = remove_prime(par.dep[0]);
			if(index == remove_prime(par.dep[1])){
				let pcl = find_p_cl_index(so,index);
				if(pcl != undefined){
					pos_view.push({te:"Compartment", title:title, type:"Matrix", p:pcl.p, cl:pcl.cl});
				}
			}
		}
	}

	return pos_view;
}


/// Given an index finds which species and classification
function find_p_cl_index(so,index)
{
	for(let p = 0; p < so.species.length; p++){
		let sp = so.species[p];
		for(let cl = 0; cl < sp.ncla; cl++){
			let claa = sp.cla[cl];
			if(claa.index == index) return {p:p, cl:cl};
		}						
	}
}

				
/// Finds a list of all chains
function find_chains(result)
{
	let list = [];
	for(let i = 0; i < result.par_sample.length; i++){
		let samp = result.par_sample[i];
		if(find_in(list,samp.chain) == undefined) list.push(samp.chain);
	}
	return list;
}
	
	
/// When chaning classification removes filters (if neccesary)
function change_remove_filter(pos)
{
	let rpf;
	switch(pos.siminf){
	case "sim":	rpf = model.sim_res.plot_filter; break;
	case "inf":	rpf = model.inf_res.plot_filter; break;
	case "ppc":	rpf = model.ppc_res.plot_filter; break;
	default: error("crf prob"); break;
	}

	let cl_now = rpf.species[pos.p].sel_class.cl;

	let filter = rpf.species[pos.p].filter;
	let j = 0;
	while(j < filter.length){
		if(filter[j].cl == pos.cl || filter[j].cl == cl_now){ filter.splice(j,1); close_bubble();}
		else j++;
	}
}
	
	
/// Adds univariate parameters	
function add_univariate(name,result,total_param_list,pos_paramview,pos_genview,der_fl)
{                                              
	let list = [];

	for(let th = 0; th < result.param.length; th++){
		let par = result.param[th];		
		if(par.variety != "define"){
			if((par.derive && der_fl) || (par.derive != true && !der_fl)){
				if(par.output == true && par.ndep_cont == 0 && par.selop == undefined){
					if(par.variety != "const"){
						list.push({th:th, index:[], name:param_name_index(par,[])});
					
						total_param_list.push({th:th, index:[], name:param_name_index(par,[])});
					}
				}
			}
		}
	}
		
	if(list.length > 0){
		let add = {te:name, param:true, raw_param:true, radio:{value:0, param:true}, list:list};
		pos_paramview.push(add);
		pos_genview.push(add);
	}
}
	
	
/// Adds multivariate parameters	
function add_multivariate(result,total_param_list,pos_paramview,pos_genview,der_fl)
{	
	for(let th = 0; th < result.param.length; th++){
		let par = result.param[th];
	
		if(par.variety != "define"){
			if((par.derive && der_fl) || (par.derive != true && !der_fl)){
				if(par.ndep_cont > 0 && par.param_fac != true && !par.dist_mat && !par.iden_mat && !par.den_vec){
					let list = [];
					let list_split = [];
					let para = true;
				
					if(par.output == true){
						if(is_symmetric(par)){
							let pli = par.list[0];
							let L = pli.length;
							for(let j = 0; j < L; j++){
								let ind=[]; ind[0] = j; ind[1] = j;
								
								let name = param_name_index(par,ind);
								list.push({th:th, index:ind, name:name});
								
								if(par.variety != "const"){
									total_param_list.push({th:th, index:ind, name:name});
								}
							}
							
							for(let j = 0; j < L; j++){
								for(let i = j+1; i < L; i++){
									let ind=[]; ind[0] = j; ind[1] = i;
									
									let name = param_name_index(par,ind);
									list.push({th:th, index:ind, name:name});
									
									if(par.variety != "const"){
										total_param_list.push({th:th, index:ind, name:name});
									}
								}
							}
						}
						else{
							let co_list = generate_co_list(par.list);
							for(let j = 0; j < co_list.length; j++){	
								let ind = co_list[j].index;
								
								let name = param_name_index(par,ind);
								list.push({th:th, index:ind, name:name});
								
								if(par.time_dep){
									if(ind[ind.length-1] == 0){
										let ind2 = copy(ind); ind2.pop();
										let spl = name.split("(");
										list_split.push({th:th, index:ind2, name:spl[0]});
									}
								}
								
								if(par.variety != "const"){
									total_param_list.push({th:th, index:ind, name:param_name_index(par,ind)});
								}
							}
						}
					}
					else para = "too big";
					
					let name = remove_eq_quote(par.full_name)
					if(der_fl) name = "Der. "+name;
					
					let ppv = {te:name, param:para, raw_param:true, radio:{value:0, param:true}, list:list, radio_split:{value:0, param:true}, list_split:list_split, th:th };
					pos_paramview.push(ppv);
					pos_genview.push(ppv);
				}
			}
		}
	}
}
	

/// Gets a list of all possible parameter views
function get_pos_paramview(result)
{
	/*
	// Determines which parameters to output
	for(let th = 0; th < result.param.length; th++){
		let par = result.param[th];
		
		par.output = true;
		if(par.list && par.type != "derive_param"){
			let N = 1; for(let i = 0; i < par.list.length; i++) N *= par.list[i].length;
			if(N > result.details.param_output_max) par.output = false;
		}
	}	
	*/
	
	let total_param_list = [];
	
	let pos_paramview = [];
	let pos_genview = [];
	
	add_univariate("Parameter",result,total_param_list,pos_paramview,pos_genview,false);

	add_multivariate(result,total_param_list,pos_paramview,pos_genview,false);
	
	add_univariate("Der. Param.",result,total_param_list,pos_paramview,pos_genview,true);

	add_multivariate(result,total_param_list,pos_paramview,pos_genview,true);
	
	result.total_param_list = total_param_list;

	if(total_param_list.length > 1 && (result.siminf == "inf" || result.siminf == "ppc")){
		pos_paramview.push({te:"Scatter", param:true, radio:{value:0, param:true}, radioy:{value:1, param:true}, list:total_param_list});
		
		pos_paramview.push({te:"Correlation", param:true, radio:{value:0, param:true}, radioy:{value:1, param:true}, list:total_param_list});
	}
	
	let list_trans = [], list_like = [], list_ic = [], list_indpop = [];
	for(let th = 0; th < result.param.length; th++){
		let par = result.param[th];
		
		switch(par.selop){
		case "tree": list_trans.push({th:th, index:[], name:par.name}); break;
		case "like": list_like.push({th:th, index:[], name:par.name}); break;
		case "ic": list_ic.push({th:th, index:[], name:par.name}); break;
		case "indpop": list_indpop.push({th:th, index:[], name:par.name}); break;
		}
	}
	
	if(list_trans.length > 0){
		let ob = {te:"Trans. Tree", param:true, radio:{value:0, param:true},  list:list_trans};
		pos_paramview.push(ob);	
		pos_genview.push(ob);	
	}
	
	if(result.siminf == "inf" || result.siminf == "ppc"){
		if(list_like.length > 0){
			let ob = {te:"Likelihoods", param:true, radio:{value:0, param:true},  list:list_like};
			pos_paramview.push(ob);	
			pos_genview.push(ob);	
		}
	
		if(list_ic.length > 0){
			let ob = {te:"Init. Pop.", param:true, radio:{value:0, param:true}, list:list_ic};
			pos_paramview.push(ob);
			pos_genview.push(ob);
		}
	
		if(list_indpop.length > 0){
			let ob = {te:"Ind. Pop.", param:true, radio:{value:0, param:true}, list:list_indpop};
			pos_paramview.push(ob);	
			pos_genview.push(ob);	
		}
	}

	for(let k = 0; k < pos_paramview.length; k++) pos_paramview[k].select_first_view = true;

	for(let k = 0; k < pos_paramview.length; k++) pos_paramview[k].bub_off = true;
	
	return {ppv:pos_paramview, pgv:pos_genview};
}


/// Checkboxes which allow
function get_param_check(result)
{
	let param_list = [];
	
	for(let i = 0; i < result.total_param_list.length; i++){
		let tpl = result.total_param_list[i];
		if(!param_list[tpl.th]){
			if(tpl.index.length == 0){
				param_list[tpl.th] = { name:tpl.name, checkb:{check:true, param:true, update:true}, tpl_ref:i};
			}
			else{
				let par = result.param[tpl.th];
				param_list[tpl.th] = { name:remove_eq_quote(par.full_name), checkb:{check:false, param:true, update:true}, list:[]};
			}
		}
		
		if(tpl.index.length > 0){
			param_list[tpl.th].list.push({ name:tpl.name, checkb:{check:false, param:true, update:true}, tpl_ref:i}); 
		}
	}
	
	for(let th = 0; th < param_list.length; th++){
		let pl = param_list[th];
		if(pl && pl.list){
			if(pl.list.length > 4){
				pl.all_checkb = { check:false, list:pl.list, all_check:true};
			}
			else{ // Switchs on if 4 or fewer elements
				pl.checkb.check = true;
				for(let k = 0; k < pl.list.length; k++){
					pl.list[k].checkb.check = true;
				}
			}
		}
	}
	
	remove_undefined_param_list(param_list)
	
	ensure_one_checked(param_list);
	
	return param_list;
}


/// Work out the number of checked parameters
function num_checked(param_list)
{
	let num = 0;
	
	for(let i = 0; i < param_list.length; i++){
		let pa = param_list[0];
		if(pa.checkb.check == true){
			let list = param_list[i].list;
			if(!list) num++;
			else{
				for(let j = 0; j < list.length; j++){
					let li = list[j];
					if(li.checkb.check == true) num++
				}
			}
		}
	}
	
	return num;
}

	
/// If no parameter selected then selects one
function ensure_one_checked(param_list)
{
	if(param_list.length == 0) return;
	
	if(num_checked(param_list) > 0) return;
	
	let pa = param_list[0];
	if(pa.all_checkb){
		pa.all_checkb.check = true;
	}
	
	if(pa.checkb){
		pa.checkb.check = true;
	}
	
	if(pa.list != undefined){
		for(let j = 0; j < pa.list.length; j++){
			pa.list[j].checkb.check = true;
		}
	}
}
	

/// Constructs a radio button for all parameters
function get_tot_param_radio(result)
{
	let param_list = [];
	for(let i = 0; i < result.total_param_list.length; i++){
		let tpl = result.total_param_list[i];
		if(!param_list[tpl.th]){
			if(tpl.index.length == 0){
				param_list[tpl.th] = { name:tpl.name, tpl_ref:i};
			}
			else{
				let par = result.param[tpl.th];
				param_list[tpl.th] = { name:remove_eq_quote(par.full_name), radio:{value:0, param:true}, list:[]};
			}
		}
		
		if(tpl.index.length > 0){
			param_list[tpl.th].list.push({ name:tpl.name, tpl_ref:i}); 
		}
	}
	
	remove_undefined_param_list(param_list);
	
	let param_radio = { radio:{value:0, param:true}, param_list:param_list};
	
	return param_radio;
}
 

/// Removes any undefined parameters from list
function remove_undefined_param_list(param_list)
{	
	let i = 0;
	while(i < param_list.length){
		if(!param_list[i]) param_list.splice(i,1);
		else i++;
	}
}
	
	
	
/// Gets possible timesteps based on dt
function get_possible_timestep(details)
{
	let dt = details.timestep;
	
	let range = Number(details.t_end) - Number(details.t_start);
	let dt_max = range;

	let pos_timestep = [];
	let pos = [1,2,4,7,10,20,40,70,100];

	if(dt < 1){
		let num = 1.0/dt;
		let d = num - Math.round(num);
		if(d*d < TINY){
			let j = 1;
			while(j < num){
				add_timestep(pos_timestep,dt,dt_max,j);
				j *= 2;
			}
			
			for(let i = 0; i < pos.length; i++){
				add_timestep(pos_timestep,dt,dt_max,num*pos[i]);
			}
		}
		else{
			for(let i = 0; i < pos.length; i++){
				add_timestep(pos_timestep,dt,dt_max,pos[i]);
			}
		}
	}
	else{
		for(let i = 0; i < pos.length; i++){
			add_timestep(pos_timestep,dt,dt_max,pos[i]);
		}
	}
	
	return pos_timestep;
}


/// Adds a timestep to the possibility
function add_timestep(pos_timestep,dt,dt_max,j)
{
	if(j*dt <= dt_max) pos_timestep.push({te:dt*j, i:j});
}

				
/// Adds bubble content which allows for a filter to be added
function filter_bubble(bu,cont)
{
	let filt=[];

	let rpf = bu.rpf;
	
	let p = model.get_p();
	
	let rpf2 = rpf.species[p];
	let cl = rpf2.sel_class.cl;
	
	for(let i = 0; i < rpf2.filter.length; i++){
		if(apply_filter(rpf2,i,subsubtab_name())){
			filt[rpf2.filter[i].cl] = "not";
		}
	}
		
	let sp = rpf.species[p];
	
	let pos=[];
	for(let cl2 = 0; cl2 < sp.ncla; cl2++){
		
		if(filt[cl2] != "not") pos.push({te:sp.cla[cl2].name, cl:cl2});	
	}
	
	if(pos.length == 0){
		cont.dx = 9;
		bubble_addtitle(cont,"Add Filter",{te:filter_text});
	
		bubble_addparagraph(cont,"There are no potential classifications which can be filtered.",0,cont.dx);
		add_end_button(cont,"OK","CloseBubble",{});	
	}
	else{
		cont.dx = 7;
		bubble_addtitle(cont,"Add Filter",{te:filter_text});
	
		for(let i = 0; i < pos.length; i++){
			cont.lay.add_button({te:pos[i].te, x:0, y:cont.y, dx:cont.dx, dy:dropdown_height, rpf:rpf, cl:pos[i].cl, ac:"AddFilter2", type:"PopFilt"});
			cont.y += dropdown_height+0.2;
		}
	
		add_end_button(cont,"OK","Done",{});
	}
}


/// Adds a filter to a population plot
function add_pop_filter(rpf,cl)
{
	let p = model.get_p();

	let sp = rpf.species[p];

	let rpf2 = rpf.species[p];
	
	let claa = sp.cla[cl];

	if(rpf2.cl_marg[cl] == true){
		 alert_help("Filter not possible","Due to a lack of memory this plot shows the average over all samples. Unfortunately, this filter cannot be applied."); 
		 return;
	}
	
	if(claa.comp_too_large){ alert_help("Too many compartments to filter"); return;}
	
	let comp_filt = [];
	let comp_name = [];
	for(let c = 0; c < claa.comp.length; c++){
		comp_filt.push({check:true});
		comp_name.push(sp.cla[cl].comp[c].name);
	}
	
	let tra_filt = [];
	let tra_name = [];
	for(let j = 0; j < claa.ntra; j++){
		let tr = claa.tra[j];
		tra_filt.push({check:true});
		tra_name.push(claa.tra[j].name);
	}
	
	let type = "pop_filt";
	let sna = subsubtab_name();
	if((sna == "Transitions" || sna == "Diagnostics") && sp.sel_class.cl == cl) type = "trans_filt";

	let filter = {type:type, name:sp.cla[cl].name, p:p, cl:cl, fraction:{check:false, update_fraction:true, p:p, cl:cl}, all_check:{check:true}, radio_sel:{value:comp_name[0], noupdate:true}, comp_name:comp_name, comp_filt:comp_filt, tra_filt:tra_filt, tra_name:tra_name, single:{}, radio:{value:"select", noupdate:true}};
	
	rpf2.filter.push(filter);

	select_bubble_but_prop("RightMenu","PopFilt",["num"],rpf2.filter.length-1);
	inter.bubble.popfilt = {rpf:rpf, filter:rpf2.filter[rpf2.filter.length-1]};		
}


/// Makes sure that fraction can only be specified for one filter
function update_popfilt_fraction(p,cl)
{	
	let rpf = get_inf_res().plot_filter;
	let filter = rpf.species[p].filter;
	for(let i = 0; i < filter.length; i++){
		let fi = filter[i];
		if(fi.cl != cl){
			if(fi.fraction.check == true){
				fi.fraction.check = false;
			}
		}	
	}
}


/// Activates when editing filter is done
function done_filter()
{
	if(inter.bubble.check_radio_press == true){
		inter.graph.reset();
	}
	
	close_bubble();	
}
	

/// Converts the knot text entries into numerical value
function get_times(knot,details,op)
{
	let t_start = details.t_start;
	let t_end = details.t_end;
	
	if(op != true){
		if(details.inf_t_end != undefined) t_end = details.inf_t_end;
		if(details.ppc_t_start != undefined) t_start = details.ppc_t_start;
		if(details.ppc_t_end != undefined) t_end = details.ppc_t_end;
	}
	
	let times = [];
	for(let k = 0; k < knot.length; k++){
		let t;
		let val = knot[k];
		if(val == "start"){		
			if((typeof t_start) == "string" && (t_start == "" || isNaN(t_start))){
				return err("The simulation start time must be specified");
			}
			val = Number(t_start);
		}
		else{
			if(val == "end"){
				if((typeof t_end) == "string" && (t_end == "" || isNaN(t_end))){
					return err("The simulation end time must be specified");
				}
				val = Number(t_end);
			}
			else{
				if(isNaN(val)){
					return err("Knot value not a number");
				}
				val = Number(val);
			}
		}
		times.push(val);
	}
	return { err:false, times:times};
}


/// Given a set of values knots and timelines 
function set_spline_value(value,times,tp)
{
	let i = 0; // Indexes times
	let div = [];
	for(let ti = 0; ti < tp.length-1; ti++){
		let tmid = (tp[ti]+tp[ti+1])/2;
		while(i+1 < times.length && times[i+1] < tmid) i++;
		if(i+1 >= times.length) error("Range problem");
		let f = (times[i+1]-tmid)/(times[i+1]-times[i]);
		div.push({t:tmid, value:f*value[i]+(1-f)*value[i+1]});
	}
	return div;
}


/// The scrollable box which allows the used to specify population filter
function filterpos_scrollable(lay)
{
	let cx = 0.5, cy = 0;
	let dx = lay.dx;
	let op = lay.op;
	
	let popfilt = inter.bubble.popfilt;
	
	let filt = popfilt.filter;
	let rpf = popfilt.rpf;
	let claa = rpf.species[filt.p].cla[filt.cl];
	
	if(rpf.species[filt.p].sel_class.cl == filt.cl){  // Filtering on observered cl
		switch(subsubtab_name()){
		case "Populations": case "Individuals":
			cy = add_checkbox_list(lay,claa.comp,"name",filt.comp_filt,cy,dx); 
			break;

		case "Transitions": case "Diagnostics":
			cy = add_checkbox_list(lay,claa.tra,"name",filt.tra_filt,cy,dx); 
			break;
		default: error("tree op not recognised"); break;
		}
	}
	else{
		if(filt.radio.value == "select"){
			cy = add_checkbox_list(lay,claa.comp,"name",filt.comp_filt,cy,dx);
		}
		else{
			cy = add_radio_list(lay,claa.comp,"name",filt.radio_sel,cy,dx);
		}
	}
	
	cy = lay.add_gap(cy,0.1);
	
	return cy;
}
