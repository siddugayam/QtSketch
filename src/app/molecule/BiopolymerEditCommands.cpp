// src/app/molecule/BiopolymerEditCommands.cpp
#include "BiopolymerEditCommands.h"
#include "BiopolymerState.h"
#include "EditableMolecule.h"

// ========== BiopolymerEditCommand ==========

BiopolymerEditCommand::~BiopolymerEditCommand() = default;

// ========== AddChainCommand ==========

void AddChainCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    Q_UNUSED(molecule);
    // Add the chain to biopolymer state
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);
    bioState.addChain(chainName, type);
}

void AddChainCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    Q_UNUSED(molecule);
    // Remove the chain from biopolymer state
    bioState.removeChain(chainId);
}

QString AddChainCommand::description() const {
    return QString("Add chain %1 (%2)").arg(chainName).arg(polymerTypeStr);
}

bool AddChainCommand::isValid() const {
    return chainId != -1 && !chainName.isEmpty();
}

// ========== RemoveChainCommand ==========

void RemoveChainCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    m_prevMolSnap = std::make_shared<MoleculeSnapshot>(molecule.snapshot());
    m_prevBioSnap = std::make_shared<BiopolymerState>(bioState);

    for (BondId bondId : bondIds) {
        molecule.removeBond(bondId);
    }
    for (AtomId atomId : atomIds) {
        molecule.removeAtom(atomId);
    }
    bioState.removeChain(chainId);
}

void RemoveChainCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    if (m_prevMolSnap && m_prevMolSnap->isValid() && m_prevBioSnap) {
        molecule.restore(*m_prevMolSnap);
        bioState = *m_prevBioSnap;
        return;
    }
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);
    bioState.addChain(chainName, type);
}

QString RemoveChainCommand::description() const {
    return QString("Remove chain %1 (%2)").arg(chainName).arg(polymerTypeStr);
}

bool RemoveChainCommand::isValid() const {
    return chainId != -1 && !chainName.isEmpty();
}

// ========== RenameChainCommand ==========

void RenameChainCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    Q_UNUSED(molecule);
    bioState.renameChain(chainId, newName);
}

void RenameChainCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    Q_UNUSED(molecule);
    bioState.renameChain(chainId, oldName);
}

QString RenameChainCommand::description() const {
    return QString("Rename chain %1 to %2").arg(oldName).arg(newName);
}

bool RenameChainCommand::isValid() const {
    return chainId != -1 && !oldName.isEmpty() && !newName.isEmpty();
}

// ========== AddResidueCommand ==========

void AddResidueCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    // In a full implementation, we would:
    // 1. Create the atoms in the molecule (if not already created)
    // 2. Create the bonds in the molecule (if not already created)
    // 3. Add the residue to the biopolymer state
    // 4. Set the residue atoms
    
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);
    int newResidueId = bioState.addResidue(chainId, {
        symbol, symbol, BiopolymerState::polymerTypeToString(type), false, "", {}
    }, position);
    
    if (newResidueId != residueId) {
        // Residue ID mismatch - this shouldn't happen
        return;
    }
    
    // Set the atoms for this residue
    if (!createdAtomIds.isEmpty()) {
        bioState.setResidueAtoms(residueId, createdAtomIds);
    }
}

void AddResidueCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    // Remove bonds first (to avoid cascading atom removal)
    for (BondId bondId : createdBondIds) {
        molecule.removeBond(bondId);
    }
    
    // Remove atoms
    for (AtomId atomId : createdAtomIds) {
        molecule.removeAtom(atomId);
    }
    
    // Remove the residue from biopolymer state
    bioState.deleteResidue(residueId);
}

QString AddResidueCommand::description() const {
    return QString("Add residue %1 at position %2 in chain %3").arg(symbol).arg(position).arg(chainId);
}

bool AddResidueCommand::isValid() const {
    return residueId != -1 && chainId != -1 && !symbol.isEmpty();
}

// ========== InsertResidueCommand ==========

void InsertResidueCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    m_prevMolSnap = std::make_shared<MoleculeSnapshot>(molecule.snapshot());
    m_prevBioSnap = std::make_shared<BiopolymerState>(bioState);
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);

    int newResidueId = (beforeResidueId >= 0)
        ? bioState.insertResidueBefore(chainId, beforeResidueId, {
              symbol, symbol, BiopolymerState::polymerTypeToString(type), false, "", {}
          })
        : bioState.addResidue(chainId, {
              symbol, symbol, BiopolymerState::polymerTypeToString(type), false, "", {}
          });
    if (residueId == -1) residueId = newResidueId;
    if (newResidueId != residueId) return;

    if (!createdAtomIds.isEmpty()) {
        bioState.setResidueAtoms(residueId, createdAtomIds);
    }
    if (newBondToNext != -1 && beforeResidueId >= 0) {
        const BiopolymerResidue* residue = bioState.residue(residueId);
        const BiopolymerResidue* nextRes = bioState.residue(beforeResidueId);
        if (residue && nextRes) {
            bioState.setResidueConnection(residueId, beforeResidueId, newBondToNext, "peptide");
        }
    }
}

void InsertResidueCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    if (m_prevBioSnap) {
        if (m_prevMolSnap && m_prevMolSnap->isValid()) {
            molecule.restore(*m_prevMolSnap);
        }
        for (auto it = createdBondIds.rbegin(); it != createdBondIds.rend(); ++it) {
            molecule.removeBond(*it);
        }
        for (AtomId atomId : createdAtomIds) {
            molecule.removeAtom(atomId);
        }
        bioState = *m_prevBioSnap;
        return;
    }
    for (auto it = createdBondIds.rbegin(); it != createdBondIds.rend(); ++it) {
        molecule.removeBond(*it);
    }
    for (AtomId atomId : createdAtomIds) {
        molecule.removeAtom(atomId);
    }
    bioState.deleteResidue(residueId);
}

QString InsertResidueCommand::description() const {
    return QString("Insert residue %1 before %2 in chain %3").arg(symbol).arg(beforeResidueId).arg(chainId);
}

bool InsertResidueCommand::isValid() const {
    return residueId != -1 && chainId != -1 && beforeResidueId != -1 && !symbol.isEmpty();
}

// ========== ReplaceResidueCommand ==========

void ReplaceResidueCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    m_prevMolSnap = std::make_shared<MoleculeSnapshot>(molecule.snapshot());
    m_prevBioSnap = std::make_shared<BiopolymerState>(bioState);

    for (BondId bondId : oldBondIds) {
        molecule.removeBond(bondId);
    }
    for (AtomId atomId : oldAtomIds) {
        molecule.removeAtom(atomId);
    }
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);
    bioState.replaceResidue(residueId, {
        newSymbol, newSymbol, BiopolymerState::polymerTypeToString(type), false, "", {}
    });
    if (!newAtomIds.isEmpty()) {
        bioState.setResidueAtoms(residueId, newAtomIds);
    }
}

void ReplaceResidueCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    for (BondId bondId : newBondIds) {
        molecule.removeBond(bondId);
    }
    for (AtomId atomId : newAtomIds) {
        molecule.removeAtom(atomId);
    }
    if (m_prevMolSnap && m_prevMolSnap->isValid() && m_prevBioSnap) {
        molecule.restore(*m_prevMolSnap);
        bioState = *m_prevBioSnap;
        return;
    }
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);
    bioState.replaceResidue(residueId, {
        oldSymbol, oldSymbol, BiopolymerState::polymerTypeToString(type), false, "", {}
    });
    if (!oldAtomIds.isEmpty()) {
        bioState.setResidueAtoms(residueId, oldAtomIds);
    }
}

QString ReplaceResidueCommand::description() const {
    return QString("Replace residue %1 with %2").arg(oldSymbol).arg(newSymbol);
}

bool ReplaceResidueCommand::isValid() const {
    return residueId != -1 && !oldSymbol.isEmpty() && !newSymbol.isEmpty();
}

// ========== DeleteResidueCommand ==========

void DeleteResidueCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    m_prevMolSnap = std::make_shared<MoleculeSnapshot>(molecule.snapshot());
    m_prevBioSnap = std::make_shared<BiopolymerState>(bioState);

    for (BondId bondId : deletedBondIds) {
        molecule.removeBond(bondId);
    }
    for (AtomId atomId : deletedAtomIds) {
        molecule.removeAtom(atomId);
    }
    bioState.deleteResidue(residueId);
    if (bondToRecreate != -1 && prevResidueId != -1 && nextResidueId != -1) {
        bioState.setResidueConnection(prevResidueId, nextResidueId, bondToRecreate, "peptide");
    }
}

void DeleteResidueCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    if (m_prevMolSnap && m_prevMolSnap->isValid() && m_prevBioSnap) {
        molecule.restore(*m_prevMolSnap);
        bioState = *m_prevBioSnap;
        return;
    }
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);
    const MonomerIdentity id{symbol, symbol, BiopolymerState::polymerTypeToString(type), false, "", {}};
    int newResidueId = (nextResidueId >= 0)
        ? bioState.insertResidueBefore(chainId, nextResidueId, id)
        : bioState.addResidue(chainId, id, position);
    if (newResidueId >= 0 && !deletedAtomIds.isEmpty()) {
        bioState.setResidueAtoms(newResidueId, deletedAtomIds);
    }
}

QString DeleteResidueCommand::description() const {
    return QString("Delete residue %1 at position %2 in chain %3").arg(symbol).arg(position).arg(chainId);
}

bool DeleteResidueCommand::isValid() const {
    return residueId != -1 && chainId != -1;
}

// ========== DeleteResidueRangeCommand ==========

void DeleteResidueRangeCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    m_prevMolSnap = std::make_shared<MoleculeSnapshot>(molecule.snapshot());
    m_prevBioSnap = std::make_shared<BiopolymerState>(bioState);

    for (BondId bondId : deletedBondIds) {
        molecule.removeBond(bondId);
    }
    for (AtomId atomId : deletedAtomIds) {
        molecule.removeAtom(atomId);
    }
    bioState.deleteResidueRange(chainId, startPosition, endPosition);
}

void DeleteResidueRangeCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    if (m_prevMolSnap && m_prevMolSnap->isValid() && m_prevBioSnap) {
        molecule.restore(*m_prevMolSnap);
        bioState = *m_prevBioSnap;
        return;
    }
    PolymerType type = BiopolymerState::polymerTypeFromString(polymerTypeStr);
    for (int i = 0; i < deletedResidueIds.size() && i < deletedSymbols.size(); ++i) {
        const QString& sym = deletedSymbols[i];
        bioState.addResidue(chainId, {
            sym, sym, BiopolymerState::polymerTypeToString(type), false, "", {}
        }, startPosition + i);
    }
}

QString DeleteResidueRangeCommand::description() const {
    return QString("Delete residues %1-%2 in chain %3").arg(startPosition).arg(endPosition).arg(chainId);
}

bool DeleteResidueRangeCommand::isValid() const {
    return chainId != -1 && startPosition >= 1 && endPosition >= startPosition &&
           deletedResidueIds.size() == deletedSymbols.size();
}

// ========== ConnectResiduesCommand ==========

void ConnectResiduesCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    m_prevMolSnap = std::make_shared<MoleculeSnapshot>(molecule.snapshot());
    m_prevBioSnap = std::make_shared<BiopolymerState>(bioState);
    if (bondId != -1 && molecule.bondOrder(bondId) < 0 && fromAtomId != -1 && toAtomId != -1) {
        bondId = molecule.addBond(fromAtomId, toAtomId, 1);
    }
    bioState.setResidueConnection(fromResidueId, toResidueId, bondId, connectionType);
}

void ConnectResiduesCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    if (bondId != -1) {
        molecule.removeBond(bondId);
    }
    if (m_prevBioSnap) {
        bioState = *m_prevBioSnap;
        return;
    }
    bioState.removeResidueConnection(fromResidueId, toResidueId);
}

QString ConnectResiduesCommand::description() const {
    return QString("Connect residues %1 and %2").arg(fromResidueId).arg(toResidueId);
}

bool ConnectResiduesCommand::isValid() const {
    return fromResidueId != -1 && toResidueId != -1 && bondId != -1 &&
           fromAtomId != -1 && toAtomId != -1;
}

// ========== SetResidueAtomsCommand ==========

void SetResidueAtomsCommand::execute(EditableMolecule& molecule, BiopolymerState& bioState) {
    Q_UNUSED(molecule);
    bioState.setResidueAtoms(residueId, newAtomIds);
}

void SetResidueAtomsCommand::invert(EditableMolecule& molecule, BiopolymerState& bioState) {
    Q_UNUSED(molecule);
    bioState.setResidueAtoms(residueId, oldAtomIds);
}

QString SetResidueAtomsCommand::description() const {
    return QString("Set atoms for residue %1").arg(residueId);
}

bool SetResidueAtomsCommand::isValid() const {
    return residueId != -1;
}

// ========== Command Builder ==========

AddChainCommand BiopolymerEditCommandBuilder::buildAddChain(
    int chainId, const QString& name, const QString& type) {
    return AddChainCommand(chainId, name, type);
}

RemoveChainCommand BiopolymerEditCommandBuilder::buildRemoveChain(
    int chainId, const QString& name, const QString& type,
    const QList<int>& residues, const QList<AtomId>& atoms, const QList<BondId>& bonds) {
    return RemoveChainCommand(chainId, name, type, residues, atoms, bonds);
}

RenameChainCommand BiopolymerEditCommandBuilder::buildRenameChain(
    int chainId, const QString& oldName, const QString& newName) {
    return RenameChainCommand(chainId, oldName, newName);
}

AddResidueCommand BiopolymerEditCommandBuilder::buildAddResidue(
    int residueId, int chainId, int position,
    const QString& symbol, const QString& type,
    const QList<AtomId>& atoms, const QList<BondId>& bonds) {
    return AddResidueCommand(residueId, chainId, position, symbol, type, atoms, bonds);
}

InsertResidueCommand BiopolymerEditCommandBuilder::buildInsertResidue(
    int residueId, int chainId, int beforeResidueId,
    const QString& symbol, const QString& type,
    const QList<AtomId>& atoms, const QList<BondId>& bonds,
    BondId newBond, BondId oldBond) {
    return InsertResidueCommand(residueId, chainId, beforeResidueId, symbol, type,
                                  atoms, bonds, newBond, oldBond);
}

ReplaceResidueCommand BiopolymerEditCommandBuilder::buildReplaceResidue(
    int residueId, const QString& oldSymbol, const QString& newSymbol, const QString& type,
    const QList<AtomId>& oldAtoms, const QList<AtomId>& newAtoms,
    const QList<BondId>& oldBonds, const QList<BondId>& newBonds,
    const QMap<AtomId, AtomId>& atomMap) {
    return ReplaceResidueCommand(residueId, oldSymbol, newSymbol, type,
                                    oldAtoms, newAtoms, oldBonds, newBonds, atomMap);
}

DeleteResidueCommand BiopolymerEditCommandBuilder::buildDeleteResidue(
    int residueId, int chainId, int position,
    const QString& symbol, const QString& type,
    const QList<AtomId>& atoms, const QList<BondId>& bonds,
    BondId bondToRecreate, int prevRes, int nextRes) {
    return DeleteResidueCommand(residueId, chainId, position, symbol, type,
                                  atoms, bonds, bondToRecreate, prevRes, nextRes);
}

DeleteResidueRangeCommand BiopolymerEditCommandBuilder::buildDeleteResidueRange(
    int chainId, int start, int end,
    const QList<int>& residueIds, const QList<QString>& symbols,
    const QString& type,
    const QList<AtomId>& atoms, const QList<BondId>& bonds,
    BondId bondToRecreate) {
    return DeleteResidueRangeCommand(chainId, start, end, residueIds, symbols, type,
                                       atoms, bonds, bondToRecreate);
}

ConnectResiduesCommand BiopolymerEditCommandBuilder::buildConnectResidues(
    int fromRes, int toRes, BondId bond,
    AtomId fromAtom, AtomId toAtom, const QString& type) {
    return ConnectResiduesCommand(fromRes, toRes, bond, fromAtom, toAtom, type);
}

SetResidueAtomsCommand BiopolymerEditCommandBuilder::buildSetResidueAtoms(
    int residueId, const QList<AtomId>& oldAtoms, const QList<AtomId>& newAtoms) {
    return SetResidueAtomsCommand(residueId, oldAtoms, newAtoms);
}
