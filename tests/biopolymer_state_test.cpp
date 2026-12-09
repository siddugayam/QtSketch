// tests/biopolymer_state_test.cpp
#include <QtTest/QtTest>
#include <QCoreApplication>

#include "BiopolymerState.h"
#include "BiopolymerExportCommands.h"
#include "BiopolymerExportSession.h"
#include "BiopolymerImportSession.h"
#include "BiopolymerModification.h"
#include "BiopolymerTerminalCommands.h"
#include "BiopolymerConnectionExtended.h"
#include "BiopolymerAsyncOperations.h"
#include "DocumentState.h"
#include "EditableMolecule.h"

class BiopolymerStateTest : public QObject {
    Q_OBJECT

private slots:
    void testCreateChain() {
        BiopolymerState state;
        
        // Test adding a chain
        int chainId = state.addChain("A", PolymerType::Peptide);
        QCOMPARE(chainId, 1);
        QCOMPARE(state.chainCount(), 1);
        QCOMPARE(state.chainIds(), QList<int>{1});
        
        const BiopolymerChain* chain = state.chain(chainId);
        QVERIFY(chain != nullptr);
        QCOMPARE(chain->name, QString("A"));
        QCOMPARE(chain->polymerType, PolymerType::Peptide);
    }
    
    void testAddResidue() {
        BiopolymerState state;
        
        int chainId = state.addChain("A", PolymerType::Peptide);
        
        MonomerIdentity ala;
        ala.symbol = "A";
        ala.alias = "Ala";
        ala.monomerClass = "AminoAcid";
        ala.ambiguous = false;
        
        int residueId = state.addResidue(chainId, ala);
        QCOMPARE(residueId, 1);
        QCOMPARE(state.allResidueIds(), QList<int>{1});
        
        const BiopolymerResidue* residue = state.residue(residueId);
        QVERIFY(residue != nullptr);
        QCOMPARE(residue->identity.symbol, QString("A"));
        QCOMPARE(residue->identity.alias, QString("Ala"));
        QCOMPARE(residue->sequencePosition, 1);
    }
    
    void testResidueAtoms() {
        BiopolymerState state;
        
        int chainId = state.addChain("A", PolymerType::Peptide);
        
        MonomerIdentity ala;
        ala.symbol = "A";
        ala.alias = "Ala";
        
        int residueId = state.addResidue(chainId, ala);
        
        // Set atom ownership
        QList<AtomId> atomIds = {1, 2, 3, 4, 5};
        state.setResidueAtoms(residueId, atomIds);
        
        QCOMPARE(state.atomsOwnedByResidue(residueId), atomIds);
        
        // Check atom-to-residue mapping
        for (AtomId atomId : atomIds) {
            QCOMPARE(state.residueOwningAtom(atomId), residueId);
        }
        
        // Check non-existent atom
        QCOMPARE(state.residueOwningAtom(999), -1);
    }
    
    void testChainValidation() {
        BiopolymerState state;
        
        int chainId = state.addChain("A", PolymerType::Peptide);
        
        MonomerIdentity ala;
        ala.symbol = "A";
        ala.alias = "Ala";
        
        int residueId1 = state.addResidue(chainId, ala);
        int residueId2 = state.addResidue(chainId, ala);
        
        // Set atoms for both residues
        state.setResidueAtoms(residueId1, {1, 2, 3});
        state.setResidueAtoms(residueId2, {4, 5, 6});
        
        // Without connections, chain should not be fully valid
        MappingValidity validity = state.validateChain(chainId);
        QVERIFY(!validity.isValid);
        QVERIFY(validity.issues.join("\n").contains("No connection between residues"));
        
        // Add connection
        state.setResidueConnection(residueId1, residueId2, 1, "peptide");
        
        // Now should be valid (assuming atoms are correct)
        validity = state.validateChain(chainId);
        QVERIFY(validity.isValid);
    }
    
    void testDeleteResidue() {
        BiopolymerState state;
        
        int chainId = state.addChain("A", PolymerType::Peptide);
        
        MonomerIdentity ala;
        ala.symbol = "A";
        ala.alias = "Ala";
        
        int residueId1 = state.addResidue(chainId, ala);
        int residueId2 = state.addResidue(chainId, ala);
        
        QCOMPARE(state.allResidueIds().size(), 2);
        
        // Delete first residue
        QVERIFY(state.deleteResidue(residueId1));
        
        QCOMPARE(state.allResidueIds().size(), 1);
        QCOMPARE(state.allResidueIds().first(), residueId2);
        
        // Check that the remaining residue has the correct position
        const BiopolymerResidue* residue = state.residue(residueId2);
        QCOMPARE(residue->sequencePosition, 1);
    }
    
    void testInsertResidue() {
        BiopolymerState state;
        
        int chainId = state.addChain("A", PolymerType::Peptide);
        
        MonomerIdentity ala;
        ala.symbol = "A";
        ala.alias = "Ala";
        
        int residueId1 = state.addResidue(chainId, ala);
        int residueId3 = state.addResidue(chainId, ala);
        
        // Insert before residue 3
        MonomerIdentity val;
        val.symbol = "V";
        val.alias = "Val";
        
        int residueId2 = state.insertResidueBefore(chainId, residueId3, val);
        QCOMPARE(residueId2, 3);
        
        // Check positions
        QCOMPARE(state.residue(residueId1)->sequencePosition, 1);
        QCOMPARE(state.residue(residueId2)->sequencePosition, 2);
        QCOMPARE(state.residue(residueId3)->sequencePosition, 3);
        
        // Check order in chain
        QCOMPARE(state.residueIdsInChain(chainId), (QList<int>{residueId1, residueId2, residueId3}));
    }

    void testAddResidueBoundaryClamping() {
        BiopolymerState state;
        int chainId = state.addChain("A", PolymerType::Peptide);

        MonomerIdentity ala;
        ala.symbol = "A";
        ala.alias = "Ala";

        MonomerIdentity gly;
        gly.symbol = "G";
        gly.alias = "Gly";

        MonomerIdentity val;
        val.symbol = "V";
        val.alias = "Val";

        MonomerIdentity leu;
        leu.symbol = "L";
        leu.alias = "Leu";

        // Seed initial residue [r1]
        int r1 = state.addResidue(chainId, ala);
        // Position 0 clamps to front -> [rZero, r1]
        int rZero = state.addResidue(chainId, gly, 0);
        // Negative position clamps to front -> [rNeg, rZero, r1]
        int rNeg = state.addResidue(chainId, val, -5);
        // Out-of-range high position clamps to end -> [rNeg, rZero, r1, rBeyond]
        int rBeyond = state.addResidue(chainId, leu, 999);

        const QList<int> expectedOrder{rNeg, rZero, r1, rBeyond};
        QCOMPARE(state.residueIdsInChain(chainId), expectedOrder);
        for (int i = 0; i < expectedOrder.size(); ++i) {
            const BiopolymerResidue *res = state.residue(expectedOrder[i]);
            QVERIFY(res != nullptr);
            QCOMPARE(res->sequencePosition, i + 1);
        }
    }
    
    void testRenameChain() {
        BiopolymerState state;
        
        int chainId = state.addChain("A", PolymerType::Peptide);
        QCOMPARE(state.chain(chainId)->name, QString("A"));
        
        QVERIFY(state.renameChain(chainId, "B"));
        QCOMPARE(state.chain(chainId)->name, QString("B"));
        
        // Rename non-existent chain should fail
        QVERIFY(!state.renameChain(999, "C"));
    }
    
    void testRemoveChain() {
        BiopolymerState state;
        
        int chainId1 = state.addChain("A", PolymerType::Peptide);
        int chainId2 = state.addChain("B", PolymerType::Peptide);
        
        QCOMPARE(state.chainCount(), 2);
        
        QVERIFY(state.removeChain(chainId1));
        QCOMPARE(state.chainCount(), 1);
        QCOMPARE(state.chainIds().first(), chainId2);
        
        // Remove non-existent chain should fail
        QVERIFY(!state.removeChain(999));
    }
    
    void testPolymerTypeSupport() {
        QVERIFY(BiopolymerState::isPolymerTypeSupported(PolymerType::Peptide));
        QVERIFY(BiopolymerState::isPolymerTypeSupported(PolymerType::DNA));
        QVERIFY(BiopolymerState::isPolymerTypeSupported(PolymerType::RNA));
        QVERIFY(!BiopolymerState::isPolymerTypeSupported(PolymerType::Unknown));
    }
    
    void testPolymerTypeConversion() {
        QCOMPARE(BiopolymerState::polymerTypeToString(PolymerType::Peptide), QString("PEPTIDE"));
        QCOMPARE(BiopolymerState::polymerTypeToString(PolymerType::DNA), QString("DNA"));
        QCOMPARE(BiopolymerState::polymerTypeToString(PolymerType::RNA), QString("RNA"));
        QCOMPARE(BiopolymerState::polymerTypeToString(PolymerType::Unknown), QString("UNKNOWN"));
        
        QCOMPARE(BiopolymerState::polymerTypeFromString("PEPTIDE"), PolymerType::Peptide);
        QCOMPARE(BiopolymerState::polymerTypeFromString("PROTEIN"), PolymerType::Peptide);
        QCOMPARE(BiopolymerState::polymerTypeFromString("DNA"), PolymerType::DNA);
        QCOMPARE(BiopolymerState::polymerTypeFromString("RNA"), PolymerType::RNA);
        QCOMPARE(BiopolymerState::polymerTypeFromString("UNKNOWN"), PolymerType::Unknown);
    }
    
    void testHasBiopolymerData() {
        BiopolymerState state1;
        QVERIFY(!state1.hasBiopolymerData());
        
        BiopolymerState state2;
        state2.addChain("A", PolymerType::Peptide);
        QVERIFY(state2.hasBiopolymerData());
    }
    
    void testSelectionSupport() {
        BiopolymerState state;
        
        int chainId = state.addChain("A", PolymerType::Peptide);
        
        MonomerIdentity ala;
        ala.symbol = "A";
        
        int residueId1 = state.addResidue(chainId, ala);
        int residueId2 = state.addResidue(chainId, ala);
        
        state.setResidueAtoms(residueId1, {1, 2, 3});
        state.setResidueAtoms(residueId2, {4, 5, 6});
        
        // Test residuesFromAtoms
        QSet<AtomId> atomSet = {1, 2, 4, 5};
        QSet<int> residueSet = state.residuesFromAtoms(atomSet);
        QCOMPARE(residueSet.size(), 2);
        QVERIFY(residueSet.contains(residueId1));
        QVERIFY(residueSet.contains(residueId2));
        
        // Test atomsFromResidues
        QSet<int> residueSet2 = {residueId1};
        QSet<AtomId> atomSet2 = state.atomsFromResidues(residueSet2);
        QCOMPARE(atomSet2.size(), 3);
        QVERIFY(atomSet2.contains(1));
        QVERIFY(atomSet2.contains(2));
        QVERIFY(atomSet2.contains(3));
    }
    
    void testIdCounters() {
        BiopolymerState state;
        
        // Initial counters should be at 1
        BiopolymerState::IdCounters counters = state.idCounters();
        QCOMPARE(counters.nextResidueId, 1);
        QCOMPARE(counters.nextChainId, 1);
        QCOMPARE(counters.nextConnectionId, 1);
        
        // Add a chain
        state.addChain("A", PolymerType::Peptide);
        counters = state.idCounters();
        QCOMPARE(counters.nextChainId, 2);
        
        // Add a residue
        MonomerIdentity ala;
        state.addResidue(1, ala);
        counters = state.idCounters();
        QCOMPARE(counters.nextResidueId, 2);
        
        // Add a connection
        state.setResidueConnection(1, 1, 1, "test");
        counters = state.idCounters();
        QCOMPARE(counters.nextConnectionId, 2);
    }

    void testCancelledTaskDoesNotStart() {
        DocumentState doc;
        BiopolymerWorkspace ws(doc);
        ExportTask task(OperationId(1), ws, "fasta", doc.biopolymerState());
        QSignalSpy startedSpy(&task, &AsyncTask::started);
        QSignalSpy finishedSpy(&task, &AsyncTask::finished);
        task.cancel();
        task.execute();
        QCOMPARE(task.progress().status, OperationStatus::Cancelled);
        QCOMPARE(startedSpy.count(), 0);
        QCOMPARE(finishedSpy.count(), 0);
    }

    void testStartedDeliveryAfterCleanup() {
        DocumentState doc;
        BiopolymerWorkspace ws(doc);
        BiopolymerAsyncOperations asyncOps(ws);
        QSignalSpy startedSpy(&asyncOps, &BiopolymerAsyncOperations::operationStarted);
        asyncOps.startValidation(doc.biopolymerState());

        // Delete the completed task before delivering its queued started signal.
        QElapsedTimer deadline;
        deadline.start();
        while (!asyncOps.allOperationIds().isEmpty() && deadline.elapsed() < 3000) {
            asyncOps.cleanupFinishedOperations();
            QThread::msleep(1);
        }
        QVERIFY(asyncOps.allOperationIds().isEmpty());
        QCOMPARE(startedSpy.count(), 0);
        QTRY_COMPARE_WITH_TIMEOUT(startedSpy.count(), 1, 3000);
        QCOMPARE(startedSpy.at(0).at(1).value<AsyncOperationType>(), AsyncOperationType::ValidateStructure);
    }

    void testExportCommandsWithoutWorkspaceAndAsyncLifecycle() {
        DocumentState doc;
        QCOMPARE(doc.bioWorkspace(), nullptr);
        QVERIFY(doc.importBiopolymerAsNew("ACDEF", "sequence"));

        ExportFastaCommand fastaCmd;
        QVERIFY(fastaCmd.canExecute(doc));
        const ExportValidation val = fastaCmd.validate(doc);
        QVERIFY(val.isValid);
        const ExportResult res = fastaCmd.execute(doc);
        QVERIFY(res.isSuccess());
        QVERIFY(res.outputText.contains("ACDEF"));

        BiopolymerExportManager mgr(doc);
        const ExportResult seqRes = mgr.exportToSequence();
        QVERIFY(seqRes.isSuccess());
        QCOMPARE(seqRes.outputText.trimmed(), QString("ACDEF"));

        BiopolymerWorkspace ws(doc);
        BiopolymerAsyncOperations asyncOps(ws);
        QSignalSpy finishedSpy(&asyncOps, &BiopolymerAsyncOperations::operationFinished);
        const OperationId opId = asyncOps.startExport("fasta", doc.biopolymerState());
        QTRY_COMPARE_WITH_TIMEOUT(finishedSpy.count(), 1, 3000);
        QCOMPARE(asyncOps.getOperationStatus(opId), OperationStatus::Completed);
        asyncOps.cleanupFinishedOperations();
    }

    void testFinishedDeliveryAfterCleanupAndCancelSafety() {
        DocumentState doc;
        QVERIFY(doc.importBiopolymerAsNew("ACDEF", "sequence"));
        BiopolymerWorkspace ws(doc);
        BiopolymerAsyncOperations asyncOps(ws);
        QSignalSpy finishedSpy(&asyncOps, &BiopolymerAsyncOperations::operationFinished);
        QSignalSpy allFinishedSpy(&asyncOps, &BiopolymerAsyncOperations::allOperationsFinished);
        QSignalSpy cancelledSpy(&asyncOps, &BiopolymerAsyncOperations::operationCancelled);

        asyncOps.startValidation(doc.biopolymerState());
        QElapsedTimer deadline;
        deadline.start();
        while (!asyncOps.allOperationIds().isEmpty() && deadline.elapsed() < 3000) {
            asyncOps.cleanupFinishedOperations();
            QThread::msleep(1);
        }
        QTRY_COMPARE_WITH_TIMEOUT(finishedSpy.count(), 1, 3000);
        QTRY_COMPARE_WITH_TIMEOUT(allFinishedSpy.count(), 1, 3000);

        const OperationId cancelId = asyncOps.startExport("fasta", doc.biopolymerState());
        asyncOps.cancelOperation(cancelId);
        // Must not deadlock or emit duplicate operationCancelled signals
        QVERIFY(cancelledSpy.count() <= 1);
        asyncOps.cancelAllOperations();
    }

    void testTerminalAndModificationOrphanCleanup() {
        BiopolymerState state;
        const int c1 = state.addChain("ChainA", PolymerType::Peptide);
        MonomerIdentity alaId;
        alaId.symbol = "A";
        alaId.alias = "Ala";
        alaId.monomerClass = "AminoAcid";
        MonomerIdentity cysId;
        cysId.symbol = "C";
        cysId.alias = "Cys";
        cysId.monomerClass = "AminoAcid";
        const int r1 = state.addResidue(c1, alaId);
        const int r2 = state.addResidue(c1, cysId);

        BiopolymerTerminal t1(state.allocateTerminalId(), c1, TerminalType::Acetyl,
                              TerminalPosition::First, "Acetyl");
        t1.residueId = r1;
        QVERIFY(state.addTerminal(t1));

        BiopolymerTerminal t2(state.allocateTerminalId(), c1, TerminalType::Amide,
                              TerminalPosition::Last, "Amide");
        t2.residueId = r2;
        QVERIFY(state.addTerminal(t2));

        BiopolymerModification m1;
        m1.modificationId = state.allocateModificationId();
        m1.residueId = r1;
        m1.type = ModificationType::Phosphorylation;
        m1.name = "Phosphorylation";
        QVERIFY(state.addModification(m1));

        BiopolymerModification m2;
        m2.modificationId = state.allocateModificationId();
        m2.residueId = r2;
        m2.type = ModificationType::Hydroxylation;
        m2.name = "Hydroxylation";
        QVERIFY(state.addModification(m2));

        QVERIFY(state.deleteResidue(r1));
        QCOMPARE(state.terminals().size(), 1);
        QCOMPARE(state.modifications().size(), 1);
        QVERIFY(state.modificationsForResidue(r1).isEmpty());

        QVERIFY(state.removeChain(c1));
        QVERIFY(state.terminals().isEmpty());
        QVERIFY(state.modifications().isEmpty());
    }

    void testRound3BiopolymerSweepRegressions() {
        // 1. RNA detection + populated result.chains + pseudoatom commit
        BiopolymerImportSession importSess;
        importSess.setSourceText("AUGC");
        const ParseResult rnaRes = importSess.parse();
        QVERIFY(rnaRes.success);
        QCOMPARE(rnaRes.chains.size(), 1);
        QCOMPARE(rnaRes.chains[0].polymerType, PolymerType::RNA);

        DocumentState doc;
        importSess.setSourceText("ACDE");
        const ParseResult pepRes = importSess.parse();
        QVERIFY(pepRes.success);
        QCOMPARE(pepRes.chains.size(), 1);
        QCOMPARE(pepRes.chains[0].polymerType, PolymerType::Peptide);
        QVERIFY(importSess.commitToState(doc.biopolymerState(), doc.molecule()));
        QCOMPARE(doc.biopolymerState().chainCount(), 1);
        QCOMPARE(doc.biopolymerState().allResidueIds().size(), 4);
        QVERIFY(doc.molecule().atomCount() >= 4);

        // 2. HELM 2.0 export
        BiopolymerExportSession exportSess(doc.biopolymerState());
        const ExportResult helmRes = exportSess.generateHelmExport();
        QVERIFY(helmRes.isSuccess());
        QCOMPARE(helmRes.outputText, QString("PEPTIDE1{A.C.D.E}$$$$V2.0"));

        // 3. ModificationDatabase retains Ser/Thr/Tyr compatibility + AddModificationCommand execute/invert/redo
        const auto& modDb = ModificationDatabase::instance();
        QVERIFY(!modDb.getModification(ModificationType::Phosphorylation, "S").name.isEmpty());
        QVERIFY(!modDb.getModification(ModificationType::Phosphorylation, "T").name.isEmpty());
        QVERIFY(!modDb.getModification(ModificationType::Phosphorylation, "Y").name.isEmpty());

        EditableMolecule modMol;
        BiopolymerState modState;
        const int mc = modState.addChain("A", PolymerType::Peptide);
        MonomerIdentity serId;
        serId.symbol = "S";
        serId.alias = "Ser";
        serId.monomerClass = "AminoAcid";
        const int rSer = modState.addResidue(mc, serId);

        AddModificationCommand addModCmd(rSer, ModificationType::Phosphorylation, "Phosphorylation");
        addModCmd.execute(modMol, modState);
        QCOMPARE(modState.modifications().size(), 1);
        const int assignedModId = modState.modifications().first().modificationId;
        QVERIFY(assignedModId >= 1);
        addModCmd.invert(modMol, modState);
        QVERIFY(modState.modifications().isEmpty());
        addModCmd.execute(modMol, modState);
        QCOMPARE(modState.modifications().size(), 1);
        QCOMPARE(modState.modifications().first().modificationId, assignedModId);

        // 4. ExtendedConnectionManager persists across instances and BiopolymerState copies
        MonomerIdentity cysId;
        cysId.symbol = "C";
        cysId.alias = "Cys";
        cysId.monomerClass = "AminoAcid";
        const int rCys1 = modState.addResidue(mc, cysId);
        const int rCys2 = modState.addResidue(mc, cysId);
        AtomId s1 = modMol.addAtom("S", 0.0, 0.0);
        AtomId s2 = modMol.addAtom("S", 1.5, 0.0);
        BondId ssBond = modMol.addBond(s1, s2, 1);
        modState.setResidueAtoms(rCys1, {s1});
        modState.setResidueAtoms(rCys2, {s2});
        {
            ExtendedConnectionManager connMgr1(modState);
            const int cid = connMgr1.addDisulfide(rCys1, rCys2, ssBond, s1, s2);
            QVERIFY(cid >= 1);
            QCOMPARE(connMgr1.allDisulfides().size(), 1);
        }
        ExtendedConnectionManager connMgr2(modState);
        QCOMPARE(connMgr2.allDisulfides().size(), 1);
        BiopolymerState copiedState(modState);
        ExtendedConnectionManager copiedMgr(copiedState);
        QCOMPARE(copiedMgr.allDisulfides().size(), 1);
    }
};

QTEST_MAIN(BiopolymerStateTest)
#include "biopolymer_state_test.moc"
