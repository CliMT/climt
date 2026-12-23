import matplotlib.pyplot as plt
import numpy as np
from datetime import timedelta
from sympl import PlotFunctionMonitor, AdamsBashforth, NetCDFMonitor, set_backend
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

# Load Titan properties
load_atmospheric_properties('titan')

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

timestep = UnytTimeDelta(minutes=30) # Larger timestep for Titan

# Initialize components
convection = EmanuelConvectionPython()
# Titan tables
radiation_sw = PicketFenceShortwave(optics="correlated_k", table="titan_sw")
radiation_lw = PicketFenceLongwave(optics="correlated_k", table="titan_lw")
slab = SlabSurface()
boundary_layer = StableBoundaryLayer()

# Initialize state
state = get_default_state([boundary_layer, convection, radiation_lw, radiation_sw, slab])

# Set initial conditions for Titan
state['surface_albedo_for_direct_shortwave'].data[:] =  0.2
state['zenith_angle'].data[:] = np.pi/4.0
state['surface_temperature'].data[:] = 94. # Titan surface temp
state['ocean_mixed_layer_thickness'].data[:] = 10
state['area_type'].data[:] = 'sea' # Methane lakes/oceans
state['eastward_wind'].data[:] = 1.0
state['northward_wind'].data[:] = 0.0
# Surface pressure on Titan is ~1.5 bar
state['surface_air_pressure'].data[:] = 150000.0

# Setup time stepper for tendency components
time_stepper = AdamsBashforth([convection, radiation_lw, radiation_sw, slab])

# Run simulation
for i in range(20):
    # Boundary layer is a Stepper
    diag_bl, state = boundary_layer(state, timestep)
    # The rest are TendencyComponents handled by AdamsBashforth
    diagnostics, state = time_stepper(state, timestep)
    
    if i % 5 == 0:
        print(f"Iteration {i}, Surface Temp: {state['surface_temperature'].data.item():.2f} K")

print("Titan simulation complete.")
