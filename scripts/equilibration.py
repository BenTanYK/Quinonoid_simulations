import BioSimSpace as BSS
import sys

def main():

    system = str(sys.argv[1]) # select 'cvta' or 'arr'
    savedir = f"inputs/{system}"

    # Parmeterise ligand
    ligand = BSS.IO.readMolecules(f'{savedir}/ligand.sdf')[0]
    process = BSS.Parameters.gaff2(ligand, net_charge=-2)
    ligand = process.getMolecule()

    tol = 1e-6
    lig_charge = ligand.charge().value()
    if abs(lig_charge + 2) > tol:
        raise ValueError('Ligand overall charge is not -2...')

    # Parameterise protein
    protein = BSS.IO.readMolecules(f"{savedir}/protein.pdb")
    chainA = protein[0]
    chainA = BSS.Parameters.ff14SB(chainA).getMolecule()
    chainB = protein[1]
    chainB = BSS.Parameters.ff14SB(chainB).getMolecule()

    # Assemble system
    system_dry = ligand + chainA + chainB

    # Solvate
    box_min, box_max = system_dry.getAxisAlignedBoundingBox()
    box_size = [y - x for x, y in zip(box_min, box_max)]
    padding = 12 * BSS.Units.Length.angstrom
    box_length = max(box_size) + 2 * padding
    system_solvated = BSS.Solvent.tip3p(molecule=system_dry, box=3 * [box_length], ion_conc=0.15)

    # Save solvated system
    BSS.IO.saveMolecules(f"{savedir}/complex_solv", system_solvated, "pdb")

    # Minimisation
    protocol_min = BSS.Protocol.Minimisation(steps=10000)
    process_min = BSS.Process.OpenMM(system_solvated, protocol=protocol_min)
    process_min.start()
    process_min.wait()
    system_min = process_min.getSystem()

    # Heating
    protocol_NVT = BSS.Protocol.Equilibration(runtime=200*BSS.Units.Time.picosecond,
                                        temperature_start=1.0*BSS.Units.Temperature.kelvin,
                                        temperature_end=300.0*BSS.Units.Temperature.kelvin,
                                        restraint="backbone")
    process_NVT = BSS.Process.OpenMM(system_min, protocol=protocol_NVT, platform='CUDA')
    process_NVT.start()
    process_NVT.wait()
    system_heated = process_NVT.getSystem()

    # NVT
    protocol_NVT_equil = BSS.Protocol.Equilibration(runtime=200*BSS.Units.Time.picosecond,
                                        temperature=300.0*BSS.Units.Temperature.kelvin,
    )
    process_NVT_equil = BSS.Process.OpenMM(system_heated, protocol=protocol_NVT_equil, platform='CUDA')
    process_NVT_equil.start()
    process_NVT_equil.wait()
    system_NVT_equil = process_NVT_equil.getSystem()

    # NPT
    protocol_NPT = BSS.Protocol.Equilibration(runtime=500*BSS.Units.Time.picosecond,
                                        pressure=1.0*BSS.Units.Pressure.atm,
                                        temperature = 300.0*BSS.Units.Temperature.kelvin)
    process_NPT = BSS.Process.OpenMM(system_NVT_equil, protocol=protocol_NPT, platform='CUDA')
    process_NPT.start()
    process_NPT.wait()
    system_equil = process_NPT.getSystem()
    BSS.IO.saveMolecules(f"{savedir}/complex_equil", system_equil, ["prm7", "rst7"])

    system_charge = system_equil.charge().value()
    if abs(system_charge) > tol:
        raise ValueError('System is not neutralised...')

if __name__ == "__main__":
    main()