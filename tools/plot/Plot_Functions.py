import numpy as np

#==============================================================================
#------------------------------------------------------------------------------
def Info_of_the_code():
	print('''	This code is written to visualized the data originated from the gravitational collapse of some theory given by a Larangian "L".
	This code has many options to run. The basic information that is needed are
		* po		= Amplitude of the scalar field
		* np		= Number of points of the coarsed grid
		* Aco		= Coupling constant of the K-essence Lagrangian
		* Fam		= Family type of the initial data (A or B)
		* Functions	= Functions to be plotted

	Thus the syntax to run the code is:
		$ PlotData  po  np  Aco  Fam  Functions [options]

	To see the functions that have been defined in the code to be plotted, run
		$ PlotData  -f

	Inside the name Function, we can give a single name (e.g. fi or pi) and the code show one unique plot.
	If more than one name Functions are passed, the code will show in the same plot all the funcion passed.

	Options/Variations for Functions:
	‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
	(*) If the user enter   	Function = all
	the code will show the main functions: fi, pi, aData and alfa in separate plots but in the same canvas (subfigures).

	(*) If the user enter   	Function = clines
	the code will plot the characteristic lines of the effective metric.
	The density of lines of this plot can bve modify by the parameter -t (see below)

	(*) If the user enter   	Function = check
	the code will print if the conditions about the variables
	grr, gtt, egrr, egtt, LX, LXX, NCC, c_sonido, det_eg, hyperb 
	are satisfied at a given time (-t option, see below).

	(*) If the first name of function if 'dr' followed by name function,
	the code will show the first derivatide of that functions.

	(*) If the first name of function if 'Qtest' followed by the name of some/all main functions,
	the code will make the convergence plot (||Q||_2) of these functions.
	To make this plot, since data for h, h/2 and h/4 are need, the code search for data with np, 2*np and 4*np,
	so, the value of np provided is the minumun value of all the 3 grid spacing.

	Options in [options]:
	‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
	(+)	-t   #t_number
		With this parameter we give the iteration number step that we want to see.
		If #t_number < 0	the code count from final to beging (e.g. '-1' -> np)
		If #t_number = all	the code will show a 'video' showing all times

		If Functions = clines  #t_number refers to the spacing/density of characteristic lines.
		e.g. #t_number = 50 is more dense than #t_number = 100

	(+)	-s   #s_number
		This parameter is usefull only when #t_number = all, and is used to plot in the video steps of #s_number,
		it means all_time[::#s_number]

	(+)	-tmax   #tmax_number
		This parameter is consider when #t_number = all, it is used to plot the video until a given iteration time.
		It means that the video will cover the range t=0 to t=#tmax_number with steps given by the option -s.

	(+)	-v   #v_number
		This parameter is usefull only when #t_number = all, and is used to manage the velocity (frames per second) of the video.
		''')

#==============================================================================
def init_cFile():
    import subprocess
    from pathlib import Path
    import ctypes as ct

    global c_functions

    lagrangian_header = Path(__file__).resolve().parents[2] / "Lagrangian.h"
    if not lagrangian_header.is_file():
        raise FileNotFoundError(f"Lagrangian header not found: {lagrangian_header}")
    library_path = Path.cwd() / ".Lagrangian.so"
    subprocess.run(
        ["gcc", "-x", "c", "-shared", "-fPIC", str(lagrangian_header), "-o", str(library_path), "-lm"],
        check=True,
    )
    c_functions = ct.CDLL(str(library_path))

    c_functions.X_term.restype = ct.c_double
    c_functions.X_term.argtypes = [ct.c_double, ct.c_double, ct.c_double]

    c_functions.Lagrangian.restype = ct.c_double
    c_functions.Lagrangian.argtypes = [ct.c_double, ct.c_double]

    c_functions.Lag_X.restype = ct.c_double
    c_functions.Lag_X.argtypes = [ct.c_double, ct.c_double]

    c_functions.Lag_XX.restype = ct.c_double
    c_functions.Lag_XX.argtypes = [ct.c_double, ct.c_double]


#==============================================================================
def FD1_2O(u, dx):
    up = np.zeros_like(u)
    up[1:-1] = (u[2:] - u[:-2])/(2.0*dx)
    up[  0 ] = (u[ 1] - u[  0])/dx
    up[ -1 ] = (u[-1] - u[-2])/dx
    return up

#==============================================================================
##-------			READING THE LAGRANGIAN OF THE THEORY  			-----------
def X_(dFile, specData):
	fi    = dFile['/'+specData+'/fi'][...]
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	Xfun  = 0.5*(pi**2 - fi**2)/aData**2
	return Xfun

##-----------------------------------------------------------------------------
def Lagrangian_(dFile, specData):
	if "c_functions" not in globals():
		init_cFile()
	Acoup = dFile['Acop'][...]
	Xterm = X_(dFile, specData)

	Lag   = np.zeros_like(Xterm)
	LagX  = np.zeros_like(Xterm)
	LagXX = np.zeros_like(Xterm)

	for i in range(Xterm.size):
		Lag[i]   = c_functions.Lagrangian(Xterm[i], Acoup)
		LagX[i]  = c_functions.Lag_X(Xterm[i], Acoup)
		LagXX[i] = c_functions.Lag_XX(Xterm[i], Acoup)

	return Lag, LagX, LagXX

#==============================================================================
##-------		METRIC AND FIELD FUNCTIONS PRESENT IN THE FILE  	-----------
def sfield_(dFile, specData):
	return dFile['/' + specData + '/sfield'][...]

##-----------------------------------------------------------------------------
def fi_(dFile, specData):
	return dFile['/' + specData + '/fi'][...]

##-----------------------------------------------------------------------------
def pi_(dFile, specData):
	return dFile['/' + specData + '/pi'][...]

##-----------------------------------------------------------------------------
def aData_(dFile, specData):
	return dFile['/' + specData + '/aData'][...]

##-----------------------------------------------------------------------------
def alfa_(dFile, specData):
	return dFile['/' + specData + '/alfa'][...]

#==============================================================================
##-------	DEFINING FUNCTIONS THAT ARE NOT PRESENT IN THE FILE  	-----------
def mass_(dFile, specData):
	grid  = dFile['grid'][...]
	aData = dFile['/'+specData+'/aData'][...]
	return 0.5*grid*(1.0 - (1./aData)**2)

##-----------------------------------------------------------------------------
def grr_(dFile, specData):
	aData = dFile['/'+specData+'/aData'][...]
	return 1/aData**2

##-----------------------------------------------------------------------------
def egrr_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	fi    = dFile['/'+specData+'/fi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	return LAG_X/aData**2 - LAG_XX*fi**2/aData**4

##-----------------------------------------------------------------------------
def gtt_(dFile, specData):
	alfa  = dFile['/'+specData+'/alfa'][...]
	return -1/alfa**2

##-----------------------------------------------------------------------------
def egtt_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	alfa  = dFile['/'+specData+'/alfa'][...]
	return -LAG_X/alfa**2 - pi**2*LAG_XX/(aData*alfa)**2

##-----------------------------------------------------------------------------
def egtr_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	fi    = dFile['/'+specData+'/fi'][...]
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	alfa  = dFile['/'+specData+'/alfa'][...]
	return pi*fi*LAG_XX/(aData**3*alfa)

##-----------------------------------------------------------------------------
def L_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	return LAG

##-----------------------------------------------------------------------------
def LX_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	return LAG_X

##-----------------------------------------------------------------------------
def LXX_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	return LAG_XX
	
##-----------------------------------------------------------------------------
def res_Gtr_(dFile, specData):

	try: pi_(dFile, str(int(specData)+1).zfill(len(specData)))
	except: specData  = str(int(specData)-1).zfill(len(specData))

	grid      = dFile['grid'][...]
	dx = grid[1] - grid[0]
	dt = dx*0.5

	pi_n    = pi_(   dFile, specData)
	fi_n    = fi_(   dFile, specData)
	aData_n = aData_(dFile, specData)
	alfa_n  = alfa_( dFile, specData)
	LX_n    = LX_(   dFile, specData)
	val_n   = -4*np.pi*grid*alfa_n*pi_n*fi_n*LX_n/aData_n

	specData  = str(int(specData)+1).zfill(len(specData))
	pi_npi    = pi_(dFile, specData)
	fi_npi    = fi_(dFile, specData)
	aData_npi = aData_(dFile, specData)
	alfa_npi  = alfa_(dFile, specData)
	LX_npi    = LX_(dFile, specData)
	val_np1 = -4*np.pi*grid*alfa_npi*pi_npi*fi_npi*LX_npi/aData_npi

	GTT = 0.5*(val_np1 + val_n) + (alfa_npi - alfa_n)/dt/(alfa_npi + alfa_n)*2

	return GTT#norm_l2(GTT)

##-----------------------------------------------------------------------------
def hyperb_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	return LAG_X + 2*X_(dFile, specData)*LAG_XX

##-----------------------------------------------------------------------------
def Xcond_(dFile, specData):
	Acoup = dFile['Acop'][...]
	return 1 - 2*X_(dFile, specData)/Acoup**2

##-----------------------------------------------------------------------------
def Xcond3_(dFile, specData):
	Acoup = dFile['Acop'][...]
	return (1 - 2*X_(dFile, specData)/Acoup**2)**3

##-----------------------------------------------------------------------------
def det_eg_(dFile, specData):
	det = egtt_(dFile, specData)*egrr_(dFile, specData) - \
					(egtr_(dFile, specData))**2
	return -det

##-----------------------------------------------------------------------------
def eigenP_(dFile, specData):
	egrr = egrr_(dFile, specData)
	egtt = egtt_(dFile, specData)
	egtr = egtr_(dFile, specData)

	t1 = egrr + egtt
	t2 = (egrr - egtt)**2 + 4*egtr**2
	return (t1 + np.sqrt(t2))/2.

##-----------------------------------------------------------------------------
def eigenN_(dFile, specData):
	egrr = egrr_(dFile, specData)
	egtt = egtt_(dFile, specData)
	egtr = egtr_(dFile, specData)
	
	t1 = egrr + egtt
	t2 = (egrr - egtt)**2 + 4*egtr**2
	return 0.5*(t1 - np.sqrt(t2))

##-----------------------------------------------------------------------------
def VP_(dFile, specData):
	egrr = egrr_(dFile, specData)
	egtt = egtt_(dFile, specData)
	egtr = egtr_(dFile, specData)

	VP = -egtr/egtt + np.sqrt((egtr/egtt)**2 - egrr/egtt)
	return VP

##-----------------------------------------------------------------------------
def VN_(dFile, specData):
	egrr = egrr_(dFile, specData)
	egtt = egtt_(dFile, specData)
	egtr = egtr_(dFile, specData)

	VN = -egtr/egtt - np.sqrt((egtr/egtt)**2 - egrr/egtt)
	return VN

##-----------------------------------------------------------------------------
def densityE_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	return -LAG + pi**2*LAG_X/aData**2

##-----------------------------------------------------------------------------
def rho_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	X  = X_(dFile, specData)
	fi = dFile['/'+specData+'/fi'][...]
	pi = dFile['/'+specData+'/pi'][...]

	if   fi.all() > pi.all(): return -LAG                # X < 0
	elif fi.all() < pi.all(): return  2*X*LAG_X - LAG    # X > 0

##-----------------------------------------------------------------------------
def P_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	fi = dFile['/'+specData+'/fi'][...]
	pi = dFile['/'+specData+'/pi'][...]
	X  = X_(dFile, specData)

	if   fi.all() > pi.all(): return LAG - 2*X*LAG_X     # X < 0
	elif fi.all() < pi.all(): return LAG                 # X > 0

##-----------------------------------------------------------------------------
def omega_(dFile, specData):
	return preasure_(dFile, specData)/rho_(dFile, specData)

##-----------------------------------------------------------------------------
def csonido_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	return LAG_X/(LAG_X + 2*X_(dFile, specData)*LAG_XX)
	
##-----------------------------------------------------------------------------
def NCC_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	fi    = dFile['/'+specData+'/fi'][...]
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	return 8*np.pi*(pi + fi)**2*LAG_X/aData**2

##-----------------------------------------------------------------------------
def ricci_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	fi    = dFile['/'+specData+'/fi'][...]
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	return -32*np.pi*LAG + 8*np.pi*(pi**2 - fi**2)*LAG_X/aData**2

##-----------------------------------------------------------------------------
def R2_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	fi    = dFile['/'+specData+'/fi'][...]
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	return (16*np.pi*LAG)**2 + 128*np.pi**2*LAG*(-pi**2 + fi**2)*LAG_X/aData**2 \
			+ (8*np.pi*(pi**2 - fi**2)*LAG_X/aData**2)**2

##-----------------------------------------------------------------------------
def F_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	return LAG_X + LAG_XX*(pi/aData)**2

##-----------------------------------------------------------------------------
def H1_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	grid  = dFile['grid'][...]
	fi    = dFile['/'+specData+'/fi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	alfa  = dFile['/'+specData+'/alfa'][...]

	dx      = grid[1] - grid[0]
	func    = grid**2*alfa/aData*fi*LAG_X
	func[0] = 0.0

	return 3*FD1_2O(func, dx)/FD1_2O(grid**3, dx)
	#return 1./grid**2

##-----------------------------------------------------------------------------
def H2_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	grid  = dFile['grid'][...]
	fi    = dFile['/'+specData+'/fi'][...]
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	alfa  = dFile['/'+specData+'/alfa'][...]

	return 8*np.pi*grid*alfa/aData*fi*pi**2*X_(dFile, specData)*LAG_X*LAG_XX

##-----------------------------------------------------------------------------
def H3_(dFile, specData):
	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, specData)
	grid  = dFile['grid'][...]
	fi    = dFile['/'+specData+'/fi'][...]
	pi    = dFile['/'+specData+'/pi'][...]
	aData = dFile['/'+specData+'/aData'][...]
	alfa  = dFile['/'+specData+'/alfa'][...]

	dx   = grid[1] - grid[0]
	func = alfa/aData*pi

	return LAG_XX*fi*pi/aData**2*FD1_2O(func, dx)

##-----------------------------------------------------------------------------
def rhsPi_(dFile, specData):
	h1 = H1_(dFile, specData)
	h2 = H2_(dFile, specData)
	h3 = H3_(dFile, specData)
	f  = F_(dFile, specData)
	return (h1 + h2 + h3)/f

#==============================================================================
##-------	DEFINING FUNCTIONS THAT MAKES CHARACTESTIC LINES  	---------------
def find_nearest(array, value):
	array = np.asarray(array)
	lis_min = []
	for val in value:
		idx = (np.abs(array - val)).argmin()
		lis_min.append(idx)
	return np.array(lis_min)

##-----------------------------------------------------------------------------
def clines_(r_pos, dFile, time, ctype):
	grid = dFile['grid'][...]
	R0   = find_nearest(grid, r_pos)

	LAG, LAG_X, LAG_XX = Lagrangian_(dFile, time)
	LAG, LAG_X, LAG_XX = LAG[R0], LAG_X[R0], LAG_XX[R0]

	Fi = dFile['/' + time + '/fi'][...][R0]
	Pi = dFile['/' + time + '/pi'][...][R0]
	AD = dFile['/' + time + '/aData'][...][R0]
	AL = dFile['/' + time + '/alfa'][...][R0]
	Xterm = X_(dFile, time)[R0]

	Nume1 = -LAG_XX*AD*AL*Fi*Pi
	Nume2 = AD**3*AL*np.sqrt(LAG_X*(LAG_X + 2*Xterm*LAG_XX))
	Denon = LAG_X*AD**4 + LAG_XX*AD**2*Pi**2

	if ctype == 'P':
		return (Nume1 + Nume2)/Denon

	elif ctype == 'N':
		return (Nume1 - Nume2)/Denon

#==============================================================================
###----------------		Function to compute the l2-NORM		-------------------
def norm_l2(u):
	l2_norm = np.sum(u**2)/len(u)
	return np.sqrt(l2_norm)

#==============================================================================
#------------------------------------------------------------------------------
def print_functions():
	print('='*45)
	print('\tFunctions defined to be plotted:')
	print('='*45)

	count = 1
	for i in labelD:
		if count%3 == 0: End='\n'
		else:            End='\t'
		print('*) {0:10s}'.format(i), end=End)
		count += 1

	if count%3 == 0: print()

