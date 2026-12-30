import matplotlib.pyplot as plt
import numpy as np
from sympl import PlotFunctionMonitor, AdamsBashforth, set_backend
from climt import (
    get_default_state, UnytBackend, UnytTimeDelta,
    EmanuelConvectionPython, SlabSurface,
    load_atmospheric_properties
)
from climt._components.picket_fence import PicketFenceLongwave, PicketFenceShortwave
from shijilBL import StableBoundaryLayer
from sympl import get_backend

# Set the active backend to Unyt for speed
set_backend(UnytBackend())
print(f"Active backend: {type(get_backend()).__name__}")

# Load Earth properties
load_atmospheric_properties('earth')

def get_data(obj):
    """Helper to get numpy array from either DataArray or UnytStateContainer."""
    if hasattr(obj, 'values'):
        return obj.values
    elif hasattr(obj, 'data'):
        return np.asarray(obj.data)
    return np.asarray(obj)

def to_units(obj, units):
    """Helper to convert units for either DataArray or UnytStateContainer."""
    if hasattr(obj, 'to_units'):
        return obj.to_units(units)
    elif hasattr(obj, 'data'):
        target_units = units.replace('mbar', 'hPa')
        sanitized_units = target_units.replace("^", "**").replace(" ", "*")
        return obj.data.to(sanitized_units)
    return obj

def plot_function(fig, state):
    fig.clf()
    ax = fig.add_subplot(2, 2, 1)
    
    heating_rate = to_units(state['air_temperature_tendency_from_convection'], 'degK day^-1')
    pressure = to_units(state['air_pressure'], 'mbar')
    
    ax.plot(get_data(heating_rate).flatten(), get_data(pressure).flatten(), '-o')
    ax.set_title('Conv. heating rate')
    ax.set_xlabel('K/day')
    ax.set_ylabel('millibar')
    ax.grid()
    ax.invert_yaxis()

    ax = fig.add_subplot(2, 2, 2)
    temp = state['air_temperature']
    ax.plot(get_data(temp).flatten(), get_data(pressure).flatten(), '-o')
    ax.set_title('Air temperature')
    ax.set_xlabel('K')
    ax.grid()
    ax.invert_yaxis()

    ax = fig.add_subplot(2, 2, 3)
    lw_tendency = state['air_temperature_tendency_from_longwave']
    sw_tendency = state['air_temperature_tendency_from_shortwave']
    ax.plot(get_data(lw_tendency).flatten(), get_data(pressure).flatten(), '-o', label='LW')
    ax.plot(get_data(sw_tendency).flatten(), get_data(pressure).flatten(), '-o', label='SW')
    ax.set_title('LW and SW Heating rates')
    ax.legend()
    ax.set_xlabel('K/day')
    ax.grid()
    ax.set_ylabel('millibar')
    ax.invert_yaxis()

    ax = fig.add_subplot(2, 2, 4)
    # Check if these fluxes exist in state
    if 'upwelling_longwave_flux_in_air' in state:
        net_flux = (state['upwelling_longwave_flux_in_air'] + 
                    state['upwelling_shortwave_flux_in_air'] - 
                    state['downwelling_longwave_flux_in_air'] - 
                    state['downwelling_shortwave_flux_in_air'])
        pressure_iface = to_units(state['air_pressure_on_interface_levels'], 'mbar')
        ax.plot(get_data(net_flux).flatten(), get_data(pressure_iface).flatten(), '-o')
        ax.set_title('Net Flux')
        ax.set_xlabel('W/m^2')
        ax.grid()
        ax.invert_yaxis()
    
    fig.tight_layout()

timestep = UnytTimeDelta(minutes=5)

# Initialize components
convection = EmanuelConvectionPython()
# Using correlated_k for Picket Fence as requested (implied by Earth/Titan context)
radiation_sw = PicketFenceShortwave(optics="correlated_k", table="earth_low_res_sw")
radiation_lw = PicketFenceLongwave(optics="correlated_k", table="earth_low_res_lw")
slab = SlabSurface()
boundary_layer = StableBoundaryLayer()

# Initialize state
# We include boundary_layer to get its default inputs/outputs into the state
state = get_default_state([boundary_layer, convection, radiation_lw, radiation_sw, slab])

# Set initial conditions
state['surface_albedo_for_direct_shortwave'].data[:] = 0.3
state['zenith_angle'].data[:] = np.pi/2.5
state['surface_temperature'].data[:] = 288.
state['ocean_mixed_layer_thickness'].data[:] = 5
state['area_type'].data[:] = 'sea'
state['eastward_wind'].data[:] = 5.0
state['northward_wind'].data[:] = 0.0

# Setup time stepper for tendency components
time_stepper = AdamsBashforth([convection, radiation_lw, radiation_sw, slab])

# Run simulation
for i in range(20):
    # 1. Stepper: Boundary layer
    diag_bl, state = boundary_layer(state, timestep)
    # Merge diagnostics from BL into state for the next components if needed
    state.update(diag_bl)
    
    # 2. Tendency components: Radiation, Convection, Slab
    diagnostics, state = time_stepper(state, timestep)
    
    if i % 5 == 0:
        print(f"Iteration {i}, Surface Temp: {state['surface_temperature'].data.item():.2f} K")

print("Earth simulation complete.")
