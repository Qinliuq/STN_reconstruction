"""NetPyNE 1.1.1 recordLFP under NEURON 9 (results/sweetspot LFP proxy).

NetPyNE's setupRecordLFP calls PtrVector.ptr_update_callback, which NEURON 9 no longer has (its data handles stay valid
when memory is reorganised, so the callback is not needed), and calculateLFP re-points every segment's i_membrane_ at
every recording step. install() replaces both with versions that set the pointers once after h.finitialize and
otherwise compute exactly NetPyNE's line-source LFP: LFP(t) = sum over cells of transfer resistance (MOhm) x i_membrane_
(nA) per segment, in mV. Only imported when cfg.recordLFP is set.
"""
import numpy as np
from neuron import h


def install():
    import netpyne.sim.setup as S
    from netpyne import sim
    from netpyne.support.recxelectrode import RecXElectrode

    def setupRecordLFP():
        nsites = len(sim.cfg.recordLFP)
        saveSteps = int(np.ceil(sim.cfg.duration / sim.cfg.recordStep))
        sim.simData['LFP'] = np.zeros((saveSteps, nsites))
        if not sim.net.params.defineCellShapes:
            sim.net.defineCellShapes()
        sim.net.calcSegCoords()
        sim.net.recXElectrode = RecXElectrode.fromConfig(sim.cfg)
        for cell in sim.net.compartCells:
            sim.net.recXElectrode.calcTransferResistance(cell.gid, cell._segCoords)
            nseg = cell.getNumberOfSegments()
            cell.imembPtr = h.PtrVector(nseg)
            cell.imembVec = h.Vector(nseg)
        sim.cvode.use_fast_imem(True)
        sim.cfg.use_fast_imem = True
        sim._lfpPtrSet = False

    def calculateLFP():
        if not getattr(sim, '_lfpPtrSet', False):
            for cell in sim.net.compartCells:
                cell.setImembPtr()
            sim._lfpTR = {cell.gid: sim.net.recXElectrode.getTransferResistance(cell.gid) for cell in sim.net.compartCells}
            sim._lfpPtrSet = True
        saveStep = int(np.floor(h.t / sim.cfg.recordStep + 1e-9))
        if not 0 < saveStep <= len(sim.simData['LFP']):
            return
        acc = np.zeros(sim.simData['LFP'].shape[1])
        for cell in sim.net.compartCells:
            acc += sim._lfpTR[cell.gid] @ cell.getImemb()
        sim.simData['LFP'][saveStep - 1, :] = acc

    S.setupRecordLFP = setupRecordLFP
    sim.setupRecordLFP = setupRecordLFP
    sim.calculateLFP = calculateLFP
