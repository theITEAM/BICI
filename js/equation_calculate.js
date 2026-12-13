"use strict";
// Functions which evaluate equations

const LEFTBRACKET=0, RIGHTBRACKET=1, FUNCDIVIDE=2, ADD=3, TAKE=4, MULTIPLY=5, DIVIDE=6, REG=7, TIME=11, NUMERIC=15, EXPFUNC=16, SINFUNC=17, COSFUNC=18, LOGFUNC=19, POWERFUNC=20, THRESHFUNC=21, UBOUNDFUNC=22, STEPFUNC=23, MAXFUNC=24, MINFUNC=25, ABSFUNC=26, SQRTFUNC=27, SIGFUNC=28, SPLINE=29;

const LINEAR_SPL=0, SQUARE_SPL=1, CUBICPOS_SPL=2, CUBIC_SPL=3;


/// Calculates an equation based on a text string
function equation_calculate(te,t,details)
{
	te = String(te);
	let eqn = setup_eqn(te);
	
	if(eqn.err == true){
		error(eqn.msg);
		return 0;
	}
	
	return calculate(eqn,t,details);
}


/// This provides an algorithm for solving cubic splines
function solve_cubic_spline(x,val,type)
{
	let cspl = { type:type};
	
	let f = copy(val);
	let n = x.length-1;
	
	if(type == CUBICPOS_SPL){
		for(let i = 0; i <= n; i++){
			if(f[i] <= 0){
				return "For a 'Cubic +ve' spline all knot values must be positive";
			}
			
			f[i] = Math.log(f[i]);
		}
	}
	
	let h=[], al=[], I=[], mu=[], z=[], a=[], b=[], c=[], d=[];
	
	for(let i = 0; i < n; i++){
		a[i] = f[i];
		h[i] = x[i+1]-x[i];
	}
	
	for(let i = 1; i < n; i++){
		al[i] = (3/h[i])*(f[i+1] - f[i]) - (3/h[i-1])*(f[i] - f[i-1]);
	}
	
	I[0] = 1; mu[0] = 0; z[0] = 0;
	
	for(let i = 1; i < n; i++){
		I[i] = 2*(x[i+1]-x[i-1]) - h[i-1]*mu[i-1];
		mu[i] = h[i]/I[i];
		z[i] = (al[i]-h[i-1]*z[i-1])/I[i];
	}
	
	for(let j = n-1; j >= 0; j--){
		let cne = 0.0; if(j < n-1) cne = c[j+1];
		c[j] = z[j] - mu[j]*cne;
		b[j] = ((f[j+1]-f[j])/h[j]) - ((h[j]*(cne+2*c[j])/3));
		d[j] = (cne-c[j])/(3*h[j]);
	}
	
	cspl.x = x; cspl.a = a; cspl.b = b; cspl.c = c; cspl.d = d;
	
	return cspl;
}


/// Calculates a cubic spline from 
function calculate_cubic_spline(xf,cspl) 
{
	let x = cspl.x;
	 
	if(xf < x[0]) return "Value '"+xf+"' outside of spline range";
	
	let i = 0;
	while(i+1 < x.length && x[i+1] < xf) i++;
	
	if(i+1 == x.length) return "Value '"+xf+"' outside of spline range";
	
	let dx = xf-x[i];
	
	let val = cspl.a[i] + cspl.b[i]*dx + cspl.c[i]*dx*dx + cspl.d[i]*dx*dx*dx;
	
	if(cspl.type == CUBICPOS_SPL) return Math.exp(val);
	return val;
}


/// Calculates a spline value
function calc_spline(t,emb,details)
{
	let knots = emb.knots;
	let value = emb.value;
	
	let times = [];
	for(let i = 0; i < knots.length; i++){
		let va = knots[i];
		if(va == "start") times.push(details.t_start);
		else{
			if(va == "end") times.push(details.t_end);
			else{
				times.push(Number(va));
			}
		}
	}
	
	switch(emb.spline){
	case LINEAR_SPL:
		{	
			let i = 0; while(i+1 < times.length && t > times[i+1]) i++;
			if(i+1 == times.length) return "Time '"+t+"' not within spline range";
			
			let f = (t-times[i])/(times[i+1]-times[i]);
			return value[i]*(1-f)+value[i+1]*f;
		}
		break;
		
	case SQUARE_SPL:
		{	
			let i = 0; while(i+1 < times.length && t >= times[i+1]) i++;
			return value[i];
		}
		break;
		
	case CUBICPOS_SPL:
	case CUBIC_SPL:
		{
			let cspl = solve_cubic_spline(times,value,emb.spline);
			if(typeof(cspl) == "string") return cspl;
			return calculate_cubic_spline(t,cspl); 	
		}	
		break;
	}
}


/// Sets up the calculation for the equation
function setup_eqn(te)
{
	te = te.replace(/×/g,"*");                      // Converts × to *

	let res = check_repeated_operator(te);
	if(res.err == true) return res;
			
	te = minus_sign_adjust(te)

	let eqn;

	let op = extract_operations(te);
	
	if(typeof op == "string") return err(op)
	else{
		if(false) print_operations(op);
		
		eqn = create_eqn(op);
		eqn.te = te;
	
		if(false) print_eqn(eqn);
	}
	
	return eqn;
}


/// Takes the text and converts it into a series of operations and objects
function extract_operations(te)
{
	let op = [];
	
	let i = 0;
  while(i < te.length){ 
		let ch = te.substr(i,1);
		
		switch(ch){
			case "\n": break;
      case "(": op.push({type:LEFTBRACKET}); break;
      case ")": op.push({type:RIGHTBRACKET}); break;
      case "|": op.push({type:FUNCDIVIDE}); break;
      case "*": op.push({type:MULTIPLY}); break;
      case "/": op.push({type:DIVIDE}); break;
			case "+": op.push({type:ADD}); break;
      case "-": op.push({type:TAKE}); break;
			case " ": break;

      default:
        let doneflag = false;
				
        if(te.substr(i,4) == "exp(" && doneflag == false){
					op.push({type:EXPFUNC}); 
          doneflag = true;
          i += 2;
        }

        if(te.substr(i,4) == "sin(" && doneflag == false){
					op.push({type:SINFUNC}); 
          doneflag = true;
          i += 2;
        }

        if(te.substr(i,4) == "cos(" && doneflag == false){
					op.push({type:COSFUNC}); 
          doneflag = true;
          i += 2;
        }

        if(te.substr(i,4) == "log(" && doneflag == false){
					op.push({type:LOGFUNC}); 
          doneflag = true;
          i += 2;
        }

        if(te.substr(i,5) == "step(" && doneflag == false){
					op.push({type:STEPFUNC}); 
					doneflag = true;
          i += 3;
        }

				if(te.substr(i,4) == "pow(" && doneflag == false){
					op.push({type:POWERFUNC}); 
          doneflag = true;
          i += 2;
        }
				
				if(te.substr(i,7) == "thresh(" && doneflag == false){
					op.push({type:THRESHFUNC}); 
          doneflag = true;
          i += 5;
        }
				
				if(te.substr(i,7) == "ubound(" && doneflag == false){
					op.push({type:UBOUNDFUNC}); 
          doneflag = true;
          i += 5;
        }
				
				if(te.substr(i,4) == "max(" && doneflag == false){
					op.push({type:MAXFUNC}); 
          doneflag = true;
          i += 2;
        }
				
				if(te.substr(i,4) == "min(" && doneflag == false){
					op.push({type:MINFUNC}); 
          doneflag = true;
          i += 2;
        }
				
				if(te.substr(i,4) == "abs(" && doneflag == false){
					op.push({type:ABSFUNC}); 
          doneflag = true;
          i += 2;
        }
				
				if(te.substr(i,5) == "sqrt(" && doneflag == false){
					op.push({type:SQRTFUNC}); 
          doneflag = true;
          i += 3;
        }
				
				if(te.substr(i,4) == "sig(" && doneflag == false){
					op.push({type:SIGFUNC}); 
          doneflag = true;
          i += 2;
        }
				
        if(doneflag == false){
			    let res = get_float(i,te);
          if(res != undefined){
						i = res.i-1; 
						op.push({type:NUMERIC, constant:res.num}); 
            doneflag = true;
          }
        }

				if(doneflag == false){
					if(te.substr(i,1) == "t" && (i == te.length-1 || notparam_list.includes(te.substr(i+1,1)))){
						op.push({type:TIME}); 
						doneflag = true;
					}
				}
				
				if(doneflag == false){
					if(i+1 < te.length && te.substr(i,2) == "〈〈"){   // Embedded parameters
						let ist = i;
						while(i < te.length && te.substr(i,1) != "〉") i++;
		
						if(i+1 >= te.length && te.substr(i,1) != "〉〉"){
							return "Problem with equation '"+te+"'. The embedded expression must be terminated by '〉〉'";
						}
			
						let cont = te.substr(ist+2,i-(ist+2));
			
						let emb = text_to_embedded(cont);
						if(typeof(emb) == "string") return "Problem with equation '"+te+"'. "+emb;
			
						if(emb.time_dep){
							op.push({type:SPLINE, emb:emb}); 
						}
						else{
							op.push({type:NUMERIC, constant:emb.value}); 
						}
						doneflag = true;
						i++;
					}
				}
			
        if(doneflag == false){
					return "Problem with equation '"+te+"'. The character '"+ch+"' is not expected.";
				}					
        break;
    }
    i++;
  }

  i = 0;                                           // Adds in unspecified multiply signs
  while(i+1 < op.length){
		if((quant(op,i) || optype(op,i,RIGHTBRACKET)) && 
		    (quant(op,i+1) || is_func(op,i+1) || optype(op,i+1,LEFTBRACKET))){		 
			let item; item.type = MULTIPLY;
      op.splice(i+1,0,item);
    }
    else i++;
  }
	
	return op;
}


/// Prints all the operation for a eqn
function print_operations(op)
{
	error("List of operations:");
	error(op);
	
	let st="";
  for(let i = 0; i < op.length; i++){
		
    switch(op[i].type){
      case LEFTBRACKET: st += "("; break;
      case RIGHTBRACKET: st += ")"; break;
			case FUNCDIVIDE: st += "|"; break;
      case EXPFUNC: st += "exp"; break;
      case SINFUNC: st += "sin"; break;
      case COSFUNC: st += "cos"; break;
      case LOGFUNC: st += "log"; break;
      case STEPFUNC: st += "step"; break;
			case POWERFUNC: st += "pow"; break;
      case THRESHFUNC: st += "thresh"; break; 
      case UBOUNDFUNC: st += "ubound"; break; 
      case MAXFUNC: st += "max"; break; 
			case MINFUNC: st += "min"; break; 
			case ABSFUNC: st += "abs"; break;
			case SQRTFUNC: st += "sqrt"; break;
			case SIGFUNC: st += "sig"; break;
      case ADD: st += "+"; break;
      case TAKE: st += "-"; break;
      case MULTIPLY: st += "*"; break;
			case DIVIDE: st += "/"; break;
      case REG: st += "R"+op[i].num; break;
      case NUMERIC: st += "numeric"+op[i].constant; break;
			case SPLINE: st += "spline"+op[i].emb.name; break;
			case TIME: st += "time"; break;
		}
    st += " ";
  }
	error(st);
}


/// Works out the sequence of eqn to generate result
function create_eqn(op)
{
	let nreg = 0;
	
	let calc=[];
	
	let flag = false;
  do{                                              // Breaks down the equations into simple pieces
    flag = false;
		
    for(let i = 0; i < op.length-1; i++){
      switch(op[i].type){
			case LEFTBRACKET: case RIGHTBRACKET:
				break;
				
			case ADD: case TAKE: case MULTIPLY: case DIVIDE:
				if(i > 0 && quant(op,i-1) == true && quant(op,i+1) == true && prio(op,i) >= prio(op,i-2) && prio(op,i) >= prio(op,i+2)){
					let add_flag = false;
					if(calc.length > 0){
						let cal = calc[calc.length-1];
						if(cal.op == op[i].type && (cal.op == ADD || cal.op == MULTIPLY)){
							if(op[i-1].type == REG && op[i-1].num == cal.reg_store){
								cal.item.push(copy(op[i+1]));
								add_flag = true;
							} 
						}
					}

					if(add_flag == true){                    // Combines with previous operation
						op.splice(i,2);
						i--;
					}
					else{                                    // Inserts a new eqn
						let cal = {op:op[i].type, reg_store:nreg, item:[]};
						cal.item.push(copy(op[i-1]));
						cal.item.push(copy(op[i+1]));
					
						calc.push(cal);
					
						i--;
						op[i].type = REG;
						op[i].num = nreg;
						op[i].constant = undefined;
				
						op.splice(i+1,2);
						nreg++;
					}
					flag = true;
				}
				break;
				
			case REG: case NUMERIC: case TIME: case SPLINE:
				if(optype(op,i-1,LEFTBRACKET) && optype(op,i+1,RIGHTBRACKET) && !is_func(op,i-2)){
					i--;
					op[i] = op[i+1];
					op.splice(i+1,2);
			 
					flag = true;
				}
				break;
				
			case FUNCDIVIDE: break;
			
			case EXPFUNC: case LOGFUNC: case SINFUNC: case COSFUNC: case STEPFUNC: case ABSFUNC: 
			case SQRTFUNC: case SIGFUNC: // Univariate
				if(optype(op,i+1,LEFTBRACKET) && quant(op,i+2) == true && optype(op,i+3,RIGHTBRACKET)){		
					let cal = {op:op[i].type, reg_store:nreg, item:[]} ;
					cal.item.push(copy(op[i+2]));
					calc.push(cal);
					
					op[i].type = REG;
					op[i].num = nreg;
				
					op.splice(i+1,3);
					nreg++;
					
					flag = true;
				}
				break;
				
			// Functions with two variables
			case POWERFUNC: case THRESHFUNC: case UBOUNDFUNC: case MAXFUNC: case MINFUNC:  
				if(optype(op,i+1,LEFTBRACKET) && quant(op,i+2) == true && optype(op,i+3,FUNCDIVIDE) && quant(op,i+4) == true && optype(op,i+5,RIGHTBRACKET)){		
					let cal = {op:op[i].type, reg_store:nreg, item:[]};
					cal.item.push(copy(op[i+2]));
					cal.item.push(copy(op[i+4]));
					calc.push(cal);
					
					op[i].type = REG;
					op[i].num = nreg;
					
					op.splice(i+1,5);
					nreg++;
					
					flag = true;
				}
				break;
      }
    }
  }while(flag == true && op.length > 1);

	if(op.length != 1) return err("Problem with expression. Calculation cannot be performed.");
	
	let ans = op[0];
	
	return {nreg:nreg, ans:ans, calc:calc}
}


/// Prints steps used for a eqn
function print_eqn(eqn)  
{
	error("For equation '"+eqn.te+"' eqn:");
	if(eqn.err == true){ error("Could not evaluate equation: "+eqn.msg); return;}

	let calc = eqn.calc;
  for(let i = 0; i < calc.length; i++){
		let st = "";
		let ca = calc[i];
	
		switch(ca.op){
		case EXPFUNC: st += "exp("; break;
		case SINFUNC: st += "sin("; break;
		case COSFUNC: st += "cos("; break;
		case LOGFUNC: st += "log("; break;
		case STEPFUNC: st += "step("; break;
		case POWERFUNC: st += "power("; break;
		case THRESHFUNC: st += "thresh("; break;
		case UBOUNDFUNC: st += "ubound("; break;
		case MAXFUNC: st += "max("; break; 
		case MINFUNC: st += "min("; break; 
		case ABSFUNC: st += "abs("; break;
		case SQRTFUNC: st += "sqrt("; break;
		case SIGFUNC: st += "sig("; break;
		case ADD: break;
		case TAKE: break;
		case MULTIPLY: break;
		case DIVIDE: break;
		default: alert_help("Equation error","Code 1"); break;
		}
			
		for(let j = 0; j < ca.item.length; j++){
			let it = ca.item[j];
			switch(it.type){
			case REG: st += "R"+it.num; break;
			case NUMERIC: st += it.constant; break;
			case SPLINE: st += "spline"; break;
			case TIME: st += "time"; break;
			default: error("Eq problem2"); break;
			}
			
			if(j != ca.item.length -1){
				switch(ca.op){
				case ADD: st += "+"; break;
				case TAKE: st += "-"; break;
				case MULTIPLY: st += "*"; break;
				case DIVIDE: st += "/"; break;
				case POWERFUNC: st += "|"; break;
				case THRESHFUNC: st += "|"; break;
				case UBOUNDFUNC: st += "|"; break;
				default: break;
				}
			}
		}
	
		switch(ca.op){
		case EXPFUNC: st += ")"; break;
		case SINFUNC: st += ")"; break;
		case COSFUNC: st += ")"; break;
		case LOGFUNC: st += ")"; break;
		case STEPFUNC: st += ")"; break;
		case POWERFUNC: st += ")"; break;
		case THRESHFUNC: st += ")"; break;
		case UBOUNDFUNC: st += ")"; break;
		default: break;
		}
			
    st += " > ";

		error(st+"R"+ca.reg_store);
  }

	let an="";
  switch(ans.type){
    case REG: an += "R"+ans.num; break;
		case NUMERIC: an += ans.constant; break;
		case SPLINE: an += "spline"; break;
		case TIME: an += "time"; break;
		default: error("Eq problem3: "+ans.type); break;
  }
  error(an+" Answer");
	error("");
}


/// Tries to get a number from a string
function get_float(i,te)
{
	let sign = 1;
	if(te.substr(i,1) == "-"){ sign = -1; i++;}

  let num = te.charCodeAt(i)-48; if(!(num >= 0 && num <= 9)) return;

  let num2 = 0.0;
  do{
    num = te.charCodeAt(i)-48;
    if(num >= 0 && num <= 9) num2 = num2*10+num;
    else break;
    i++;
  }while(i < te.length);

  if(te.substr(i,1) == "."){                       // Looks for a decimal point
    i++;
    let fac = 0.1;
    do{
			num = te.charCodeAt(i)-48;
      if(num >= 0 && num <= 9){ num2 += fac*num; fac /= 10;}
      else break;
      i++;
    }while(i < te.length);
  }

	return {num:sign*num2, i:i};
}


/// Determines if a quantity exists
function quant(op,i)
{
  if(i < 0 || i >= op.length) return false;
  switch(op[i].type){
	case REG: case NUMERIC: case SPLINE: case TIME: return true;
  default: return false;
	}
}


/// Determines if a operator is a particular type
function optype(op,i,type)
{
	if(i < 0 || i >= op.length) return false;
  if(op[i].type == type) return true;
	return false;
}


/// Determines if a function exists
function is_func(op,i)
{
  if(i < 0 || i >= op.length) return false;
  switch(op[i].type){
	case EXPFUNC: case SINFUNC: case COSFUNC: case LOGFUNC: case POWERFUNC: 
	case THRESHFUNC: case UBOUNDFUNC: 
	case STEPFUNC: case MAXFUNC: case MINFUNC: case ABSFUNC: case SQRTFUNC: case SIGFUNC:
		return true;
	default: return false;
	}
}


/// Gives the relative priority of an operator
function prio(op,i)
{
  if(i < 0 || i >= op.length) return -1;
  switch(op[i].type){
    case ADD: return 0;
    case TAKE: return 0;
    case MULTIPLY: return 1;
    case DIVIDE: return 1;
    default: return -1;
  }
}


/// Copies with minus signs which don't have a number before them
function minus_sign_adjust(te)
{
	let within_embed = false;
	
  let i = 0;                                             
  while(i < te.length){
		if(i+1 < te.length){
			let two = te.substr(i,2);
			if(two == "〈〈") within_embed = true;
			if(two == "〉〉") within_embed = false;
		}
		
    if(te.substr(i,1) == "-" && within_embed == false){
      if(i == 0 && te.substr(i,1) == "-") te = "0"+te;
      else{
        if(te.substr(i-1,1) == "(" || te.substr(i-1,1) == "|") te = te.substr(0,i)+"0"+te.substr(i);
        else i++;
      }
    }
    else i++;
  }

	return te;
}


/// Performs an operation of a set of numbers 
function calculate_operation(op,num)
{
	let N = num.length;
	
	switch(op){
	case ADD:
		{
			let ans = 0.0; 
			for(let i = 0; i < N; i++) ans += num[i];
			return ans;
		}
		
	case TAKE:
		if(N != 2) error("For TAKE should be 2");
		return num[0]-num[1]; 
	
	case MULTIPLY:
		{
			let ans = 1.0; 
			for(let i = 0; i < N; i++) ans *= num[i];
			return ans;
		}
		
	case DIVIDE:
		if(N != 2) error("For DIVIDE should be 2");
		if(num[1] == 0) error("Equation '"+te_raw+"' caused a division by zero."); 
		return num[0]/num[1]; 
		
	case EXPFUNC:
		if(N != 1) error("For EXPFUNC should be 1");
		return Math.exp(num[0]); 
			
	case SINFUNC:
		if(N != 1) error("For SINFUNC should be 1");
		return Math.sin(num[0]); 
	
	case COSFUNC: 
		if(N != 1) error("For COSFUNC should be 1");
		return Math.cos(num[0]); 
		
	case LOGFUNC: 
		if(N != 1) error("For LOGFUNC should be 1");
		if(num[0] <= 0) error("For equation '"+te_raw+"' the quantity inside the log became negative."); 
		return Math.log(num[0]);
		
	case STEPFUNC:
		if(N != 1) error("For STEPFUNC should be 1");
		if(num[0] > 0) return 1;
		return 0; 
		
	case POWERFUNC:
		if(N != 2) error("For POWERFUNC should be 2");
		return Math.pow(num[0],num[1]);
	
	case THRESHFUNC:
		if(N != 2) error("For THRESHFUNC should be 2");
		if(num[0] < num[1]) return 0;
		return num[0];
		
	case UBOUNDFUNC:
		if(N != 2) error("For UBOUNDFUNC should be 2");
		if(num[0] > num[1]) return Infinity;
		return num[0];
		
	case MAXFUNC:
		if(N != 2) error("For MAXFUNC should be 2");
		if(num[0] > num[1]) return num[0];
		return num[1]; 
		
	case MINFUNC:
		if(N != 2) error("For MINFUNC should be 2");
		if(num[0] < num[1]) return num[0];
		return num[1]; 
		
	case ABSFUNC:
		if(N != 1) error("For MINFUNC should be 1");
		if(num[0] > 0) return num[0]; 
		return -num[0];
		
	case SQRTFUNC:
		if(N != 1) error("For SQRTFUNC should be 1");
		if(num[0] < 0) alert_help("Equation error","Cannot have a negative quantity in a sqaure root");
		return Math.sqrt(num[0]);
		
	case SIGFUNC:
		if(N != 1) error("For SIGFUNC should be 1");
		return 1/(1+Math.exp(-num[0]));
		
	default: alert_help("Equation error","Code 2"); break;
	}
	
	return 0;
}


/// Calculates the value for an equation
function calculate(eqn,t,details) 
{
 	let regcalc=[];

	let warn = "";
	
	let calc = eqn.calc;
  for(let i = 0; i < calc.length; i++){
		let ca = calc[i];
		
		let item = ca.item;
		let N = item.length;
		
		let num=[];
		
		for(let j = 0; j < N; j++){
			let it = item[j];
			
			switch(it.type){
				case REG: num[j] = regcalc[it.num]; break;
				case NUMERIC: num[j] = it.constant; break;
				case SPLINE:
					{
						let val = calc_spline(t,it.emb,details); 
						if(typeof(val) == "string") warn = val; 
						else num[j] = val;
					}
					break;
				case TIME: num[j] = t; break;
				default: warn = "Code3"; break;
			}
		}
		
		if(warn != "") break;
		
	  regcalc[ca.reg_store] = calculate_operation(ca.op,num);
	}

	if(warn == ""){
		let ans	= eqn.ans;
		switch(ans.type){
			case REG: return regcalc[ans.num];
			case NUMERIC: return ans.constant;
			case SPLINE:
				{
					let val = calc_spline(t,ans.emb,details); 
					if(typeof(val) == "string") warn = val;
					else return val;
				}
				break;
			case TIME: return t;
			default: break;
		}
	}
	
	alert_help("Equation error","A problem has occured calculating equation '"+eqn.te+"'.\n"+warn); 
}


/// Provides a name for an operator
function op_name(type)
{
	switch(type){
	case ADD: return "addition '+'";
	case TAKE: return "subtraction '-'";
	case MULTIPLY: return "multiplication '×'";
	case DIVIDE: return "division '/'"; 
	default: break;
	}
	return "";
}


/// Checks for any repeated operators in expression
function check_repeated_operator(te)
{
	let op=[];
	
	for(let i = 0; i < te.length; i++){
		let ch = te.substr(i,1);
		if(ch != " "){
			switch(ch){
			case "(": op.push({type:LEFTBRACKET, i:i}); break;
			case ")": op.push({type:RIGHTBRACKET, i:i}); break;
			case "×": case "*": op.push({type:MULTIPLY, i:i}); break;
			case "/": op.push({type:DIVIDE, i:i}); break;
			case "+": op.push({type:ADD, i:i}); break;
			case "-": op.push({type:TAKE, i:i}); break;
			default: op.push({type:"non", i:i}); break;
			}
		}
	}
	
	// Cannot be empty
	if(op.length == 0){
		return err("Expression is empty.",0);
	}
	
	// This allows for "*" used in branching probabilities
	if(op.length == 1 && op[0].type == MULTIPLY) return success();
	
	// Cannot have just an operator
	if(op.length == 1){
		switch(op[0].type){
		case ADD: case TAKE: case MULTIPLY: case DIVIDE:
			return err("Expression cannot be simply "+op_name(op[0].type)+".",0);
		default: break;
		}
	}
	
	// Cannot have "(*..." or "(/..." or "*..." or "/..."
	// Cannot have "...+-*/)" or "...+-*/" 
	for(let i = 0; i < op.length; i++){
		let ty = op[i].type;
		switch(ty){
		case ADD: case TAKE: case MULTIPLY: case DIVIDE:
			if(i+1 == op.length){
				return err("Cannot have operator "+op_name(ty)+" at the end",i);
			}
			else{
				if(op[i+1].type == RIGHTBRACKET){
					return err("Cannot have operator "+op_name(ty)+" next to right bracket ')'",i);
				}
			}
			
			if(i == 0){
				if(ty == MULTIPLY || ty == DIVIDE){
					return err("Cannot have operator "+op_name(ty)+" at the start",0);
				}
			}
			else{
				if(op[i-1].type == LEFTBRACKET && (ty == MULTIPLY || ty == DIVIDE)){
					return err("Cannot have operator "+op_name(ty)+" after left bracket '('",i);
				}
			}
			break;
		
		default: break;
		}
	}
	
	if(op.length > 0){
		// Cannot have operators next to  each other
		for(let i = 0; i < op.length-1; i++){
			switch(op[i].type){
			case ADD: case TAKE: case MULTIPLY: case DIVIDE:
				switch(op[i+1].type){
				case ADD: case TAKE: case MULTIPLY: case DIVIDE:
					return err("Cannot have operators "+op_name(op[i].type)+" and "+op_name(op[i+1].type)+" next to each other",i+1);
				default: break;
				}
			default: break;
			}
		}
	
		// Cannot have empty brackets
		for(let i = 0; i < op.length-1; i++){
			if(op[i].type == LEFTBRACKET && op[i+1].type == RIGHTBRACKET){
				return err("Cannot have brackets '()' with no content.",i+1);
			}
		}			
	}
	
	return success();
}

