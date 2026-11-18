import openmm as mm
import openmm.app as app
import openmm.unit as unit
import sys
import os

run_number = int(sys.argv[1])
system = str(sys.argv[2]) # select 'cvta' or 'arr'
savedir = f"results/{system}/run{run_number}"

if not os.path.exists(savedir): # Make save directory if it doesn't yet exist
    os.makedirs(savedir)

"""System setup"""

dt = 4*unit.femtoseconds 

# Load param and coord files
inpcrd = app.AmberInpcrdFile(f'inputs/{system}/complex_equil.rst7')
prmtop = app.AmberPrmtopFile(f'inputs/{system}/complex_equil.prm7', periodicBoxVectors=inpcrd.boxVectors)

system = prmtop.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1.0*unit.nanometer, constraints=app.HBonds, hydrogenMass=3.0*unit.amu)  
integrator = mm.LangevinMiddleIntegrator(300.0000*unit.kelvin, 1.0000/unit.picosecond, dt)

simulation = app.Simulation(prmtop.topology, system, integrator)
simulation.context.setPositions(inpcrd.positions)

# Add reporters to output data
simulation.reporters.append(app.StateDataReporter(f'{savedir}/system.csv', 50000, step=True, time=True, potentialEnergy=True, kineticEnergy=True, totalEnergy=True, temperature=True, volume=True, density=True, speed=True))
simulation.reporters.append(app.DCDReporter(f'{savedir}/traj.dcd', 100000)) # save frame every 400 ps

# Minimise energy 
simulation.minimizeEnergy()
simulation.context.setVelocitiesToTemperature(300.0000*unit.kelvin)

"""1000 ns simulation"""

simulation.step(250000000)