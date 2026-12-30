from sympl import initialize_numpy_arrays_with_properties, get_constant
from sympl import Stepper
import numpy as np
from numba import jit
from climt._core.condensibles import CondensibleParams, get_condensible_params, _sat_vap_pressure


# @jit(nopython=True)
def calculate_fields_flux(air_temp, air_press, air_press_int, surf_temp, surf_press, spec_hum, north_wind, east_wind, Rd, Cp_dry, g,
                         P0, k, z0, Ri_c, surf_hum, scaling, wind_threshold, cond):

    eps_v = (cond.RV / Rd) - 1.0
    eps = Rd / cond.RV

    z_a =  (Rd*air_temp*(1+eps_v*spec_hum)/g) * np.log(surf_press/air_press)
    if(np.any(air_temp<0)):
        print("TEMP GOING NEGATIVE, z_a BLOWING UP")
        for i in air_temp:
            if(i<0):
                print(i)

    for i in range(surf_temp.shape[0]):
        es = _sat_vap_pressure(surf_temp[i], cond.species_id)
        p_hpa = surf_press[i] / 100.0
        surf_hum[i] = eps * es / (p_hpa - (1.0 - eps) * es) * scaling[i]

    surf_hum[surf_hum>1] = 1
    pot_temp_a = air_temp * np.power((P0/air_press), Rd/Cp_dry)
    pot_temp_surf = surf_temp * np.power((P0/surf_press), Rd/Cp_dry)
    pot_virt_temp_a = pot_temp_a*(1+eps_v*spec_hum)
    pot_virt_temp_surf = pot_temp_surf*(1+eps_v*surf_hum)
    
    wind_a = np.sqrt(np.power(north_wind, 2)+np.power(east_wind, 2))
    wind_a[np.where(wind_a<wind_threshold)]=wind_threshold

    rho_a = air_press/(Rd * (1+eps_v*spec_hum) * air_temp)
    layer_thickness = (air_press_int[0]-air_press_int[1])/g

    Ri_a = g*z_a*(pot_virt_temp_a-pot_virt_temp_surf)/(pot_virt_temp_surf*wind_a*wind_a)

    # calculate drag coefficients
    C=np.zeros(Ri_a.shape)
    F=np.zeros(Ri_a.shape)

    C=(k*k*np.power(np.log(z_a/z0), -2)) #Drag coefficient just for neutral conditions, other conditions appear irrelevant in the formulations to follow.
    b=1
    #UNSTABLE Case, approaching neutral conditions
    mask=Ri_a <= 0
    C[mask]=(k*k*np.power(np.log(z_a[mask]/z0), -2))*(1-b*Ri_a[mask]/(1+(7.4*C[mask]*b*np.sqrt(z_a[mask]/z0))*np.sqrt(np.absolute(Ri_a[mask]))))
    
    #STABLE Case
    mask=( Ri_a>0)
    C[mask]=(k*k*np.power(np.log(z_a[mask]/z0), -2))/np.power((1+(b/2)*Ri_a[mask]),2)

    mask=Ri_a>10
    C[mask]=(k*k*np.power(np.log(z_a[mask]/z0), -2))/np.power((1+(b/2)*10),2)

    mask=Ri_a<-5
    C[mask]=(k*k*np.power(np.log(z_a[mask]/z0), -2))*(1+b*5/(1+(7.4*C[mask]*b*np.sqrt(z_a[mask]/z0))*np.sqrt(np.absolute(5))))


    return pot_temp_a, pot_temp_surf, wind_a, rho_a, layer_thickness, Ri_a, C


# @jit(nopython=True)
def flux(air_temp,spec_hum, north_wind, east_wind, sat_spec_hum, rho, pot_temp, pot_temp_surf,
        wind, layer_thickness, Cp_dry, timestep, north_stress, east_stress, sens_flux, lat_flux, C, cond, neutral_drag_ratio):
    
    temp = rho*C*wind
    north_stress[:] = temp*north_wind[0]
    east_stress[:] = temp*east_wind[0]
    sens_flux[:] = -temp*Cp_dry*(pot_temp-pot_temp_surf)/neutral_drag_ratio
    evap = temp*(spec_hum[0]-sat_spec_hum)/neutral_drag_ratio
    lat_flux[:] = -cond.LV0*evap
    # print("sens flux: ",np.max(sens_flux))
    # print("sens flux: ",np.min(sens_flux))
    # print("evap: ",np.max(evap))
    # print("temp 364: ",temp[364])
    # print("air temp 5,43: ",air_temp[0,364])
    
    flux_limit=200
    if(np.any(sens_flux>flux_limit)):
        for i in range(0,len(sens_flux)):
            if(sens_flux[i]>flux_limit):
                # print("Thresholding to ",flux_limit)
                sens_flux[i]=flux_limit
        # print("sens flux: ",np.max(sens_flux))

    """
    moist_limit=6.5e-05
    if(np.any(evap>moist_limit)):
        for i in range(0,len(evap)):
            if(evap[i]>moist_limit):
                print("Thresholding to ",moist_limit)
                evap[i]=moist_limit
        # print("sens flux: ",np.max(sens_flux))
    """
    air_temp[0] = air_temp[0]+sens_flux\
            / (Cp_dry*layer_thickness) * timestep
    spec_hum[0] = spec_hum[0]-evap\
            / (layer_thickness) * timestep
    north_wind[0] = north_wind[0]-north_stress\
            / (layer_thickness) * timestep
    east_wind[0] = east_wind[0]-east_stress\
            / (layer_thickness) * timestep



# @jit
def calculate_fields_boundary(air_temp,spec_hum,north_wind, east_wind, air_press_int, surf_temp, surf_press,
                            sat_spec_hum, Rd, P0, Cp_dry, g, fb, Ri_a, C, k, Ri_c, z0, h, wind_threshold, cond):

    eps_v = (cond.RV / Rd) - 1.0
   
    air_temp_int = 0.5*(air_temp[1:] +
                                       air_temp[:-1])
    spec_hum_int = 0.5*(spec_hum[1:] +
                                         spec_hum[:-1])
    north_wind_int = 0.5*(north_wind[1:]+north_wind[:-1])
    east_wind_int = 0.5*(east_wind[1:]+east_wind[:-1])
    rho = air_press_int[1:-1]/(Rd * (1+eps_v *
                                              spec_hum_int) *
                                              air_temp_int)

    # print("calculate_fields_boundary: spec_hum= ",spec_hum)

    n, col = np.shape(air_temp_int)[0], np.shape(air_temp_int)[1]
    
    wind_int = np.sqrt(np.power(north_wind_int, 2) +
                           np.power(east_wind_int, 2))
    
    wind_int[np.where(wind_int<wind_threshold)]=wind_threshold

    pot_virt_temp = air_temp_int *(1+eps_v*spec_hum_int)*\
        np.power((P0/air_press_int[1:-1]), Rd/Cp_dry) 
    pot_virt_temp_surf = surf_temp *(1+eps_v*sat_spec_hum)*\
        np.power((P0/surf_press), Rd/Cp_dry) 
    
    # print("pot_vert_temp_surf: ",np.max(pot_virt_temp_surf),np.min(pot_virt_temp_surf))

    z_int = np.cumsum(Rd*(1+eps_v*spec_hum_int) *air_temp_int/g *np.log(air_press_int[:-2]/air_press_int[1:-1]), axis=0)
    
    del_z=z_int[1:,:]-z_int[0:-1,:]
    del_z=np.append([z_int[0,:]],del_z,axis=0)

    del_u=wind_int[1:,:]-wind_int[0:-1,:]
    del_u=np.append([wind_int[0,:]],del_u,axis=0)
    # print(np.shape(del_u))
    
    # print("wind_int at 170: ",wind_int[:,170])
    del_u[np.where(del_u<wind_threshold)]=wind_threshold
    # print("del_u at 170: ",del_u[:,170])
    
    
    del_pot_virt_temp = pot_virt_temp[1:,:] - pot_virt_temp[:-1,:]
    del_pot_virt_temp = np.append([pot_virt_temp[0,:] - pot_virt_temp_surf], del_pot_virt_temp, axis=0)

    pot_virt_temp_lower = pot_virt_temp[:-1,:]
    pot_virt_temp_lower = np.append([pot_virt_temp_surf], pot_virt_temp_lower, axis=0)

    Rich = g*del_z*del_pot_virt_temp/(pot_virt_temp_lower*del_u*del_u)
    

    h[:] = z_int[(np.argmax(Rich > Ri_c, axis=0),range(col))]

    diff = np.zeros((n,col))

    h_cast = np.broadcast_to(h,(n,col))
    Ria_cast = np.broadcast_to(Ri_a,(n,col))
    # C_cast = np.broadcast_to(C,(n,col))
    wind_a_cast = np.broadcast_to(wind_int[0],(n,col))

    
    # print("Ri sample profile: ",Ria_cast[:,loc_index])
    # print("Ri sample profile: ",Ria_cast[:,loc_index])
    indices = np.where(surf_temp == np.min(surf_temp))
    """
    print(indices)
    loc_index=indices
    print(surf_temp[indices])
    print("h: ",h_cast[:,loc_index])
    print("z_int: ",z_int[:,loc_index])
    print("Rich: ",Rich[:,loc_index])
    print("min of h_cast: ",np.min(h_cast))
    print("max of h_cast: ",np.max(h_cast))
    """
    b=9.4
    lambda_var=100

    #Surface fluxes and diffusion values
    mask = z_int<75
    mask_stable = Ria_cast>0
    mask_unstable=Ria_cast<=0
    mask1=  np.logical_and(mask, mask_unstable) 
    mask2 = np.logical_and(mask, mask_stable) 
    
    diff[mask1]=(wind_a_cast[mask1]/del_z[mask1])*np.power((k*z_int[mask1]/(1+k*z_int[mask1]/lambda_var)),2)*(1-b*Ria_cast[mask1]/(1+(7.4*(k*k*np.power(np.log(z_int[mask1]/z0), -2))*b*np.sqrt(z_int[mask1]/z0))*np.sqrt(np.absolute(Ria_cast[mask1]))))
    diff[mask2]=(wind_a_cast[mask2]/del_z[mask2])*np.power((k*z_int[mask2]/(1+k*z_int[mask2]/lambda_var)),2)/np.power((1+(b/2)*Ria_cast[mask2]),2)
    

    
    #NEW STUFF:----------------------------------------------------------------    
    #Above the surface layer
    # mask=np.logical_and(z_int>=75,z_int<=5000)
    mask=(z_int>=75)
    mask_stable=Rich>0
    mask_unstable=Rich<=0
    mask_eddy_unstable=np.logical_and(mask,mask_unstable)

    c=7.4*np.power((k*z_int[mask_eddy_unstable]/(1+k*z_int[mask_eddy_unstable]/lambda_var)),2)*b*np.power(np.power((z_int[mask_eddy_unstable]+del_z[mask_eddy_unstable])/z_int[mask_eddy_unstable],1/3)-1,3/2)/(np.sqrt(z_int[mask_eddy_unstable])*np.power(del_z[mask_eddy_unstable],3/2))
    # diff[mask]=np.abs(del_u[mask]/del_z[mask])*np.power((k*z_int[mask]/(1+k*z_int[mask]/lambda_var)),2)*(1-b*Rich[mask]/(1+(7.4*(k*k*np.power(np.log(z_int[mask]/z0), -2))*b*np.sqrt(z_int[mask]/z0))*np.sqrt(np.absolute(Rich[mask]))))
    diff[mask_eddy_unstable]=np.abs(del_u[mask_eddy_unstable]/del_z[mask_eddy_unstable])*np.power((k*z_int[mask_eddy_unstable]/(1+k*z_int[mask_eddy_unstable]/lambda_var)),2)*(1-b*Rich[mask_eddy_unstable]/(1+(c)*np.sqrt(np.absolute(Rich[mask_eddy_unstable]))))

    # mask2 = np.logical_and(mask, mask_add) 
    mask_eddy_stable=np.logical_and(mask,mask_stable)
    diff[mask_eddy_stable]=np.abs(del_u[mask_eddy_stable]/del_z[mask_eddy_stable])*np.power((k*z_int[mask_eddy_stable]/(1+k*z_int[mask_eddy_stable]/lambda_var)),2)/np.power((1+(b/2)*Rich[mask_eddy_stable]),2)

    
    if(np.any(diff<0)):
        x=input("NEGATIVE DIFFUSION")
    
    diff=np.absolute(diff)
    diff[np.where(diff<1e-03)]=0
    """"
    print("Rich at 200: ",Rich[:,200])
    print(z_int[:,200])
    print(del_z[:,200])
    print((pot_virt_temp[:,200]-pot_virt_temp_surf[200]))
    print(pot_virt_temp_surf[200])
    print(diff[:,200])
    
    loc=np.where(surf_temp==np.max(surf_temp))

    print("Rich at ",loc,Rich[:,loc])
    print(z_int[:,loc])
    print(del_z[:,loc])
    print((pot_virt_temp[:,loc]-pot_virt_temp_surf[loc]))
    print(pot_virt_temp_surf[loc])
    print(diff[:,loc])

    print("Rich at 170: ",Rich[:,170])
    print(z_int[:,170])
    print(del_z[:,170])
    print((pot_virt_temp[:,170]-pot_virt_temp_surf[170]))
    print(pot_virt_temp_surf[170])
    print(diff[:,170])
    print("Diff max: ",np.max(diff))
    print("Diff min: ",np.min(diff))
    """
    return rho, diff  


# @jit(nopython=True)
def TDMAsolver(a, b, c, d):
        
        n, m = np.shape(d)[0], np.shape(d)[1]
        w = np.zeros((n-1,m))
        g = np.zeros((n,m))
        p = np.zeros((n,m))

        w[0] = c[0]/b[0]
        g[0] = d[0]/b[0]

        for i in range(1, n-1):
            w[i] = c[i]/(b[i] - a[i-1]*w[i-1])
        for i in range(1, n):
            g[i] = (d[i] - a[i-1]*g[i-1])/(b[i] - a[i-1]*w[i-1])
        p[n-1] = g[n-1]
        for i in range(n-1, 0, -1):
            p[i-1] = g[i-1] - w[i-1]*p[i]

        return p


# @jit(nopython=True)
def boundary(air_temp, spec_hum,north_wind, east_wind, air_press, air_press_int, rho, diff, g, P0, Rd, Cp, timestep):

    n, col = air_temp.shape[0], air_temp.shape[1]

    diag_m = np.zeros((n,col))
    diag_p = np.zeros((n,col))

    temp = g*g*rho*rho*diff*timestep/(air_press[:-1]-air_press[1:])

    diag_m[1:] = temp* 1/(air_press_int[1:-1]-air_press_int[2:])
    diag_p[:-1] = temp*1/(air_press_int[:-2]-air_press_int[1:-1])

    diag=1+diag_m+diag_p
    original_air_temp=[]
    original_air_temp=np.copy(air_temp)
    air_temp[:] = (TDMAsolver(-diag_m[1:],diag,-diag_p[:-1],air_temp*np.power((P0/air_press), Rd/Cp)))/np.power((P0/air_press), Rd/Cp)
    # print("post diffusion temp negative: ",np.any(air_temp<0), np.min(air_temp<0))
    delta_air_temp=air_temp-original_air_temp
    # print("np.max of delta_Air_temp: ",np.max(delta_air_temp))
    spec_hum[:] = TDMAsolver(-diag_m[1:],diag,-diag_p[:-1],spec_hum)
    

    original_v=[]
    original_v=np.copy(north_wind)
    north_wind[:] = TDMAsolver(-diag_m[1:],diag,-diag_p[:-1],north_wind)
    delta_v=north_wind-original_v

    original_u=[]
    original_u=np.copy(east_wind)
    east_wind[:] = TDMAsolver(-diag_m[1:],diag,-diag_p[:-1],east_wind)
    delta_u=east_wind-original_u
    # print("max spec hum, northwind, eastwind: ",np.max(spec_hum),np.max(east_wind),np.max(north_wind))
    return delta_air_temp,delta_u,delta_v



class StableBoundaryLayer(Stepper):


    input_properties = {
        'air_temperature': {
            'dims': ['mid_levels', '*'],
            'units': 'degK',
        },
        'specific_humidity': {
            'dims': ['mid_levels', '*'],
            'units': 'kg/kg',
        },
        'air_pressure': {
            'dims': ['mid_levels', '*'],
            'units': 'Pa',
        },
        'air_pressure_on_interface_levels': {
            'dims': ['interface_levels', '*'],
            'units': 'Pa',
        },
        'northward_wind': {
            'dims': ['mid_levels', '*'],
            'units': 'm s^-1',
        },
        'eastward_wind': {
            'dims': ['mid_levels', '*'],
            'units': 'm s^-1',
        },
        'surface_air_pressure': {
            'dims': ['*'],
            'units': 'Pa',
        },
        'surface_temperature': {
            'dims': ['*'],
            'units': 'degK',
        },
        'area_type': {
            'dims': ['*'],
            'units': 'dimensionless',
        },
    }

    output_properties = {
        'air_temperature': {
            'dims': ['mid_levels', '*'],
            'units': 'degK',
        },
        'specific_humidity': {
            'dims': ['mid_levels', '*'],
            'units': 'kg/kg',
        },
        'northward_wind': {
            'dims': ['mid_levels', '*'],
            'units': 'm s^-1',
        },
        'eastward_wind': {
            'dims': ['mid_levels', '*'],
            'units': 'm s^-1',
        },
    }

    diagnostic_properties = {
        'surface_upward_sensible_heat_flux': {
            'dims': ['*'],
            'units': 'W m^-2',
        },
        'surface_upward_latent_heat_flux': {
            'dims': ['*'],
            'units': 'W m^-2',
        },
        'northward_wind_stress': {
            'dims': ['*'],
            'units': 'Pa',
        },
        'eastward_wind_stress': {
            'dims': ['*'],
            'units': 'Pa',
        },
        'boundary_layer_height': {
            'dims': ['*'],
            'units': 'm',
        },
        'surface_specific_humidity': {
            'dims': ['*'],
            'units': 'kg/kg',
        },
        'diffusive_change_in_air_temp':{
            'dims': ['mid_levels','*'],
            'units': 'degK',
        },
        'diffusive_change_in_east_wind':{
            'dims': ['mid_levels','*'],
            'units': 'm s^-1',
        },
        'diffusive_change_in_north_wind':{
            'dims': ['mid_levels','*'],
            'units': 'm s^-1',
        }
    }

    def __init__(self, scaling_land=1, von_karman_constant=0.4, roughness_length=0.1,
                 specific_fraction=0.1, reference_pressure=100000,
                 critical_richardson_number=40, wind_threshold=5.0, neutral_drag_ratio=0.74, **kwargs):
        """
        Args:
        roughness_length:
            A measure of the surface roughness.
        specific_fraction:
            A parameter used in the calculation of diffusion coefficients.
        reference_pressure:
            The reference pressure used in the potential temperature
            calculations.
        critical_richardson_number:
            A set threshold value which determines the diffusion coefficients
            and the height of the boundary layer.
        """

        self._scaling_land = scaling_land
        self._k = von_karman_constant
        self._z0 = roughness_length
        self._fb = specific_fraction
        self._P0 = reference_pressure
        self._Ric = critical_richardson_number
        self._wind_threshold = wind_threshold
        self._neutral_drag_ratio = neutral_drag_ratio
        
        self._cond = get_condensible_params()
        self._update_constants()

        super(StableBoundaryLayer, self).__init__(**kwargs)

    def _update_constants(self):

        self._Rd = get_constant('gas_constant_of_dry_air', 'J kg^-1 K^-1')
        self._Cp =\
            get_constant('heat_capacity_of_dry_air_at_constant_pressure',
                         'J kg^-1 K^-1')
        self._g = get_constant('gravitational_acceleration', 'm s^-2')

    def array_call(self, state, timestep):
        """
        Takes temperature, humidty and wind profiles for each column and
        returns diffused temperature, humidity and wind profiles.
        """

        new_state = initialize_numpy_arrays_with_properties(
            self.output_properties, state, self.input_properties
        )

        new_state['air_temperature'][:] = state["air_temperature"]
        new_state['specific_humidity'][:] = state['specific_humidity']
        new_state['northward_wind'][:] = state['northward_wind']
        new_state['eastward_wind'][:] = state['eastward_wind']

        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, state, self.input_properties
        )

        area_type=state['area_type'].astype(str)
        scaling=np.ones(area_type.shape)
        mask = area_type=='land'
        scaling[mask]=self._scaling_land

        pot_temp_a, pot_temp_surf, wind_a, rho_a, layer_thickness, Ri_a, C = \
        calculate_fields_flux(state["air_temperature"][0], state['air_pressure'][0], state['air_pressure_on_interface_levels'],
                            state['surface_temperature'], state['surface_air_pressure'], state['specific_humidity'][0],
                             state['northward_wind'][0], state['eastward_wind'][0], self._Rd, self._Cp, self._g,
                             self._P0, self._k, self._z0, self._Ric, diagnostics['surface_specific_humidity'], scaling, self._wind_threshold, self._cond)

        rho, diff = \
        calculate_fields_boundary(state["air_temperature"],state['specific_humidity'],state['northward_wind'], state['eastward_wind'],
                                state['air_pressure_on_interface_levels'],state['surface_temperature'], state['surface_air_pressure'],
                                diagnostics['surface_specific_humidity'], self._Rd, self._P0, self._Cp, self._g, self._fb, Ri_a, C,
                                self._k, self._Ric, self._z0, diagnostics['boundary_layer_height'], self._wind_threshold, self._cond)

        flux(new_state['air_temperature'],new_state['specific_humidity'],new_state['northward_wind'], new_state['eastward_wind'],
            diagnostics['surface_specific_humidity'], rho_a, pot_temp_a, pot_temp_surf, wind_a, layer_thickness, self._Cp,
            float(timestep.total_seconds()),diagnostics['northward_wind_stress'], diagnostics['eastward_wind_stress'],
            diagnostics['surface_upward_sensible_heat_flux'], diagnostics['surface_upward_latent_heat_flux'], C, self._cond, self._neutral_drag_ratio)
        

        diagnostics['diffusive_change_in_air_temp'],diagnostics['diffusive_change_in_east_wind'],diagnostics['diffusive_change_in_north_wind']=boundary(new_state['air_temperature'],new_state['specific_humidity'],new_state['northward_wind'], new_state['eastward_wind'],
                state['air_pressure'], state['air_pressure_on_interface_levels'], rho, diff, self._g, self._P0, self._Rd, self._Cp,
                float(timestep.total_seconds()))
        
        
        return diagnostics, new_state