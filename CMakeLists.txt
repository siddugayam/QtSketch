cmake_minimum_required(VERSION 3.24)
project(sketchQmlDesktop LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Only the shipped app target (sketch) and its molecule_model library get -O2 below.
# Test executables are left at the default (no optimization flags, since CMAKE_BUILD_TYPE
# is intentionally left unset here) so the edit-build-test loop used constantly during
# development stays as fast as possible -- -O2 on a file the size of IupacNamer.cpp would
# add real seconds to every single-file rebuild for no benefit to a test binary.

find_package(Qt6 6.8 REQUIRED COMPONENTS Core Gui Qml Quick QuickControls2 Concurrent Svg SvgWidgets Test)
qt_standard_project_setup(REQUIRES 6.8)
qt_policy(SET QTP0004 OLD)

if (MSVC)
    # MSVC gives every executable a 1 MB stack, while Linux and macOS give the main thread
    # 8 MB. The IUPAC namer's deep recursion does not fit in 1 MB when built with MSVC
    # (iupac_namer_test ended in a stack overflow), so reserve the same 8 MB here.
    add_link_options(/STACK:8388608)
endif()

option(QTSKETCH_WITH_IMAGO "Link EPAM Imago for image-to-structure recognition when imago/ is present" ON)

if (MSVC)
    # Official EPAM MSVC build (indigo-libs-windows-x86_64, v1.43.0) — the vendored
    # indigo/lib/indigo.dll is MinGW-built (Itanium-mangled exports) and cannot be
    # linked directly by link.exe. indigo.lib/indigo-inchi.lib here are generated import
    # libraries (dumpbin /exports -> .def -> lib.exe /def:), since EPAM's MSVC zip ships
    # only DLLs.
    set(INDIGO_LIB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/indigo-libs-windows-x86_64/lib/windows-x86_64)
    set(INDIGO_LIB ${INDIGO_LIB_DIR}/indigo.lib)
    set(INDIGO_INCHI_LIB ${INDIGO_LIB_DIR}/indigo-inchi.lib)
    set(INDIGO_RENDERER_LIB ${INDIGO_LIB_DIR}/indigo-renderer.lib)
    set(INDIGO_RUNTIME_FILES
        ${INDIGO_LIB_DIR}/indigo.dll
        ${INDIGO_LIB_DIR}/indigo-inchi.dll
        ${INDIGO_LIB_DIR}/indigo-renderer.dll
        ${INDIGO_LIB_DIR}/msvcp140.dll
        ${INDIGO_LIB_DIR}/vcruntime140.dll
        ${INDIGO_LIB_DIR}/vcruntime140_1.dll
    )
elseif (APPLE)
    # packaging/macos/fetch_indigo.sh fills indigo/ with the EPAM macOS libraries;
    # packaging/macos/build_imago.sh builds imago/ from source (EPAM publishes no
    # prebuilt Imago binaries for any platform).
    set(INDIGO_LIB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/indigo/lib)
    set(INDIGO_LIB ${INDIGO_LIB_DIR}/libindigo.dylib)
    set(INDIGO_INCHI_LIB ${INDIGO_LIB_DIR}/libindigo-inchi.dylib)
    set(INDIGO_RENDERER_LIB ${INDIGO_LIB_DIR}/libindigo-renderer.dylib)
    set(IMAGO_LIB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/imago/lib)
    set(IMAGO_LIB ${IMAGO_LIB_DIR}/libimago.dylib)
    set(CMAKE_BUILD_RPATH ${INDIGO_LIB_DIR} ${IMAGO_LIB_DIR})
elseif (UNIX)
    # Linux: packaging/linux/fetch_indigo.sh fills indigo/ with the EPAM Linux
    # libraries; packaging/linux/build_imago.sh builds imago/ from source (EPAM
    # publishes no prebuilt Imago binaries for any platform).
    set(INDIGO_LIB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/indigo/lib)
    set(INDIGO_LIB ${INDIGO_LIB_DIR}/libindigo.so)
    set(INDIGO_INCHI_LIB ${INDIGO_LIB_DIR}/libindigo-inchi.so)
    set(INDIGO_RENDERER_LIB ${INDIGO_LIB_DIR}/libindigo-renderer.so)
    set(IMAGO_LIB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/imago/lib)
    set(IMAGO_LIB ${IMAGO_LIB_DIR}/libimago.so)
    set(CMAKE_BUILD_RPATH ${INDIGO_LIB_DIR} ${IMAGO_LIB_DIR})
else()
    set(INDIGO_LIB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/indigo/lib)
    set(IMAGO_LIB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/imago/lib)
    set(INDIGO_LIB ${INDIGO_LIB_DIR}/indigo.dll)
    set(INDIGO_INCHI_LIB ${INDIGO_LIB_DIR}/indigo-inchi.dll)
    set(INDIGO_RENDERER_LIB ${INDIGO_LIB_DIR}/indigo-renderer.dll)
    set(IMAGO_LIB ${IMAGO_LIB_DIR}/imago.dll)
    set(INDIGO_RUNTIME_FILES ${INDIGO_LIB} ${INDIGO_INCHI_LIB} ${INDIGO_RENDERER_LIB})
endif()

set(IMAGO_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/imago/include)
if (NOT EXISTS "${IMAGO_INCLUDE_DIR}/imago_c.h" AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/packaging/imago_c.h")
    set(IMAGO_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/packaging)
endif()
if (QTSKETCH_WITH_IMAGO AND IMAGO_LIB AND EXISTS "${IMAGO_LIB}")
    set(QTSKETCH_HAS_IMAGO 1)
    if (WIN32 AND NOT MSVC)
        list(APPEND INDIGO_RUNTIME_FILES ${IMAGO_LIB})
    endif()
    message(STATUS "Imago enabled: ${IMAGO_LIB}")
else()
    set(QTSKETCH_HAS_IMAGO 0)
    set(IMAGO_LIB "")
    message(STATUS "Imago library not found or disabled; building stub ImagoService")
endif()


# Central naming source list: IupacNamer + its fused-ring geometry helpers
set(IUPAC_NAMING_SOURCES
    src/app/IupacNamer.h src/app/IupacNamer.cpp
    src/app/NamingTrace.h src/app/NamingTrace.cpp
    src/app/FusedRingOrientation.h src/app/FusedRingOrientation.cpp
    src/app/FusedRingDirectionDetector.h src/app/FusedRingDirectionDetector.cpp
    src/app/NamingTypes.h src/app/GraphTypes.h
    src/app/NamingValidation.h src/app/NamingValidation.cpp
    src/app/RetainedRingTypes.h src/app/RetainedRingTypes.cpp
    src/app/RetainedRingMatcher.h src/app/RetainedRingMatcher.cpp
    src/app/PeripheralNumbering.h src/app/PeripheralNumbering.cpp
    src/app/FusionGraphContext.h src/app/FusionGraphContext.cpp
    src/app/FusedSystemTopology.h src/app/FusedSystemTopology.cpp
    src/app/BareFusedHydrocarbonNamer.h src/app/BareFusedHydrocarbonNamer.cpp
    src/app/SystemLocant.h
    src/app/FusionConstruction.h src/app/FusionConstruction.cpp
    src/app/FusionConstructionInternal.h
    src/app/FusionConstructionClassifyAndTree.cpp
    src/app/FusionConstructionDecomposeAndMerge.cpp
    src/app/FusionConstructionNumberingAndScore.cpp
    src/app/FusionConstructionDescriptor.cpp
    src/app/FusionConstructionNameSearch.cpp
    src/app/FusionConstructionNameAssemble.cpp
    src/app/FusionConstructionSkeletalFallback.cpp
    src/app/FusionConstructionBridgedFallback.cpp
    src/app/NameAssembly.h src/app/NameAssembly.cpp
    src/app/IupacIsotopeNamer.h src/app/IupacIsotopeNamer.cpp
    src/app/IupacChargedNamer.h src/app/IupacChargedNamer.cpp
    src/app/IupacVonBaeyerInternal.h
    src/app/IupacVonBaeyerNamer.h src/app/IupacVonBaeyerNamer.cpp
    src/app/IupacVonBaeyerBridges.cpp
    src/app/IupacVonBaeyerKekule.cpp
    src/app/IupacVonBaeyerBicyclicGraphs.cpp
    src/app/IupacVonBaeyerPolycyclic.cpp
    src/app/IupacSpiroPeripheralNamer.h src/app/IupacSpiroPeripheralNamer.cpp
    src/app/IupacSpiroRingNamer.cpp
    src/app/IupacRingClassifierInternal.h
    src/app/IupacRingClassifier.h src/app/IupacRingClassifier.cpp
    src/app/IupacRingFusionClassifier.cpp
    src/app/IupacRingMonocyclicClassifier.cpp
    src/app/IupacRingSmallHeteroClassifier.cpp
    src/app/IupacFusionNamer.h src/app/IupacFusionNamer.cpp
    src/app/IupacFusionInternal.h
    src/app/IupacFusionBenzoClassify.cpp
    src/app/IupacFusionBenzoAssemble.cpp
    src/app/IupacFusionTwoRingSetup.cpp
    src/app/IupacFusionTwoRingValidateAndCand.cpp
    src/app/IupacFusionTwoRingSelectAndFormat.cpp
    src/app/IupacFusionLinearSetupAndCarbocycle.cpp
    src/app/IupacFusionLinearReclassify.cpp
    src/app/IupacFusionLinearCandidatesAndRoots.cpp
    src/app/IupacFusionLinearPrecompAndShortCircuit.cpp
    src/app/IupacFusionLinearBlockSearch.cpp
    src/app/IupacFusionLinearFinalize.cpp
    src/app/IupacFusionBranchingSetupAndClassify.cpp
    src/app/IupacFusionBranchingReclassifyAndParent.cpp
    src/app/IupacFusionBranchingDescriptors.cpp
    src/app/IupacFusionBranchingFinalize.cpp
    src/app/IupacSpecialtyFunctionalNamer.h src/app/IupacSpecialtyFunctionalNamer.cpp
    src/app/IupacSpecialtyInternal.h src/app/IupacSpecialtySulfurDiimineNamer.cpp
    src/app/IupacSpecialtySufexNamer.cpp
    src/app/IupacSpecialtySiliconSeleniumNamer.cpp
    src/app/IupacSpecialtyPhosphorusImidateNamer.cpp
    src/app/IupacSpecialtySulfurAcylNamer.cpp
    src/app/IupacSpecialtyHeteroatomNamer.cpp
    src/app/IupacSpecialtyThiocarbamateOximeNamer.cpp
    src/app/IupacSpecialtyCarbamoylTelluriumNamer.cpp
    src/app/IupacSpecialtySulfatePhosphiteSulfenylNamer.cpp
    src/app/IupacSpecialtySelenoacylSulfinylamineNamer.cpp
    src/app/IupacSpecialtyPeroxySelenoamideArsenicNamer.cpp
    src/app/IupacSpecialtyPhosphorohalidateThioanhydrideGermaneNamer.cpp
    src/app/IupacSpecialtyHaloboranePhosphaneTrisulfaneNamer.cpp
    src/app/IupacSpecialtyBoranamineGroup14AntimonyNamer.cpp
    src/app/IupacSpecialtyPnictogenAmineChalcogenoboraneNamer.cpp
    src/app/IupacSpecialtyGroup14AmineChalcogenNamer.cpp
    src/app/IupacSpecialtyStibanamineGroup14EsterNamer.cpp
    src/app/IupacSpecialtyPhosphoselenoTelluroNamer.cpp
    src/app/IupacSpecialtyPhosphohalideTelluronylNamer.cpp
    src/app/IupacSpecialtyTelluroPhosphorusPolynuclearNamer.cpp
    src/app/IupacHeteroParentNamer.cpp
    src/app/IupacDinuclearOxoacidNamer.cpp
    src/app/IupacOniumSaltNamer.h
    src/app/IupacSaltNamer.cpp
    src/app/IupacCyclicQuatNamer.cpp
    src/app/IupacOniumProxyNamer.cpp
    src/app/IupacIminiumSulfoniumNamer.cpp
    src/app/IupacPhosphoniumSulfoniumNamer.cpp
    src/app/IupacAcyclicQuatAmmoniumNamer.cpp
    src/app/IupacBisQuatAmmoniumNamer.cpp
    src/app/IupacSection4Namer.h
    src/app/IupacInorganicOrganometallicNamer.cpp
    src/app/IupacChargedIsotopeNamer.cpp
    src/app/IupacCarboxylateAnionNamer.cpp
    src/app/IupacNitrogenAnionZwitterionNamer.cpp
    src/app/IupacSection4DiamineAmidoximeNamer.cpp
    src/app/IupacSection4AcyclicAmineNamer.cpp
    src/app/IupacSection4CyclicAmineCarbamateNamer.cpp
    src/app/IupacSection4AmideSulfonamideNamer.cpp
    src/app/IupacSection4ImineAmidineGuanidineNamer.cpp
    src/app/IupacSection4UreaNamer.cpp
    src/app/IupacSection4ThioureaDisulfideNamer.cpp
    src/app/IupacSection4EsterThioamideHydrazideNamer.cpp
    src/app/IupacCoreInternal.h
    src/app/IupacCoreTypesAndState.h
    src/app/IupacCoreSubstituentInternal.h
    src/app/IupacCoreRingInternal.h
    src/app/IupacCoreChainAndDispatchInternal.h
    src/app/IupacPrincipalSuffixHelpers.cpp
    src/app/IupacAcyclicChainParentNamer.cpp
    src/app/IupacPrincipalNSubHelpers.cpp
    src/app/IupacPrincipalNSubBuilder.cpp
    src/app/IupacDivalentRingSubNamer.cpp
    src/app/IupacChainWithRingSubSelect.cpp
    src/app/IupacChainWithRingSubAssemble.cpp
    src/app/IupacStereoFormatter.cpp
    src/app/IupacAminoHydrazinylSubNamer.cpp
    src/app/IupacAzoTriazenylNamer.cpp
    src/app/IupacRootlessGroupClassifier.cpp
    src/app/IupacDivalentLinkerBridgeNamer.cpp
    src/app/IupacDivalentLinkerChainNamer.cpp
    src/app/IupacSeniorParentSelector.cpp
    src/app/IupacSubtreeHelpers.cpp
    src/app/IupacSubtreeOxygenNitrogenNamer.cpp
    src/app/IupacSubtreeChalcogenNamer.cpp
    src/app/IupacSubtreeCarbonPnictogenNamer.cpp
    src/app/IupacRingSubClassifier.cpp
    src/app/IupacRingSubCandidateScorer.cpp
    src/app/IupacRingSubAssembler.cpp
    src/app/IupacRingAssemblyCandidateNamer.cpp
    src/app/IupacSpiroComponentResolver.cpp
    src/app/IupacRingSystemSubDiscovery.cpp
    src/app/IupacRingSystemSubPolySpiroVonBaeyer.cpp
    src/app/IupacRingSystemSubFusionRetained.cpp
    src/app/IupacRingSystemSubAssembler.cpp
    src/app/IupacBranchGraphEarlyNamer.cpp
    src/app/IupacBranchGraphPrimaryPathNamer.cpp
    src/app/IupacBranchGraphFallbackPreflight.cpp
    src/app/IupacBranchGraphFallbackEval.cpp
    src/app/IupacEarlyAtomGroupHelpers.cpp
    src/app/IupacAcyloxyStereoHelpers.cpp
    src/app/IupacAmidoChalcogenHelpers.cpp
    src/app/IupacFusedSubstituentHelpers.cpp
    src/app/IupacFunctionalGroupAcylScan.cpp
    src/app/IupacFunctionalGroupFinalize.cpp
    src/app/IupacChainParentSeniorDispatch.cpp
    src/app/IupacNaphthaleneScorer.cpp
    src/app/IupacNaphthaleneAssembler.cpp
    src/app/IupacFusedParentContextPrep.cpp
    src/app/IupacMonoSpiroCandidateBuilder.cpp
    src/app/IupacMonoSpiroParentAssembler.cpp
    src/app/IupacFusedParentAssembler.cpp
    src/app/IupacSubstitutedRetainedParentNamer.cpp
    src/app/IupacVonBaeyerParentAssembler.cpp
    src/app/IupacFusedSpiroParentAssembler.cpp
    src/app/IupacRetainedCageNamer.cpp
    src/app/IupacBicyclicPhase27Prep.cpp
    src/app/IupacBicyclicPhase27Assemble.cpp
    src/app/IupacPolyVonBaeyerPolyspiroNamer.cpp
    src/app/IupacDispiroSpirobiBicyclicNamer.cpp
    src/app/IupacTwoRingSpiroEpoxyPolySpiroNamer.cpp
    src/app/IupacFusionTopologyPolyAssemblyNamer.cpp
    src/app/IupacLinearRingAssemblyNamer.cpp
    src/app/IupacBridgedFusedPolycyclicNamer.cpp
    src/app/IupacPeriFusedPolycyclicNamer.cpp
    src/app/IupacBenzoHeteroPurineNamer.cpp
    src/app/IupacPentalenePyrrolizineNamer.cpp
    src/app/IupacQuinolizineHeteroBicyclicNamer.cpp
    src/app/IupacSymmetricMultiplicativePairNamer.cpp
    src/app/IupacPhase44FusedChainNamer.cpp
    src/app/IupacPhase44DisjointMultiRingNamer.cpp
    src/app/IupacPhase3DirectRingPairNamer.cpp
    src/app/IupacPhase3BiphenylAndNaphthaleneNamer.cpp
    src/app/IupacMonocyclicPrepAndHeteroAcids.cpp
    src/app/IupacMonocyclicCandidateGen.cpp
    src/app/IupacMonocyclicCandidateScorer.cpp
    src/app/IupacMonocyclicSubCollectAndStem.cpp
    src/app/IupacMonocyclicSuffixAndAssemble.cpp
    src/app/IupacAcyclicPreDispatchAndScanA.cpp
    src/app/IupacAcyclicFunctionalScanB.cpp
    src/app/IupacAcyclicMultiEsterAndPathSelect.cpp
    src/app/IupacAcyclicPathScoreAndTiebreak.cpp
    src/app/IupacAcyclicSubstituentCollector.cpp
    src/app/IupacAcyclicNameAssembler.cpp
    src/app/IupacMultiCompTopologyAndSystemHelper.cpp
    src/app/IupacMultiCompComponentDriver.cpp
    src/app/IupacMultiCompTwoRingFusedSpiro.cpp
    src/app/IupacMultiCompTwoRingHeteroBicyclic.cpp
    src/app/IupacMultiCompThreePlusRingNamer.cpp
    src/app/IupacRuntimeBridgeAndState.cpp
    src/app/IupacEarlyChargeNOxidePreflight.cpp
    src/app/IupacGraphBuildAndIsotopePreflight.cpp
    src/app/IupacEarlyParentsAndBiRingAssembly.cpp
    src/app/IupacHeteroatomSystemClassifier.cpp
    src/app/IupacMonoRingSubstituentScan.cpp
    src/app/IupacRingSubDemotionAndPolyScan.cpp
    src/app/retained/HydrocarbonFamily.h src/app/retained/HydrocarbonFamily.cpp
    src/app/retained/QuinolineFamily.h src/app/retained/QuinolineFamily.cpp
    src/app/retained/IndoleFamily.h src/app/retained/IndoleFamily.cpp
    src/app/retained/TricyclicNFamily.h src/app/retained/TricyclicNFamily.cpp
    src/app/retained/PhenoxazineFamily.h src/app/retained/PhenoxazineFamily.cpp
    src/app/retained/ChromeneXanthineFamily.h src/app/retained/ChromeneXanthineFamily.cpp
    src/app/retained/PhosphorusArsenicFamily.h src/app/retained/PhosphorusArsenicFamily.cpp
)

set_source_files_properties(Theme.qml PROPERTIES QT_QML_SINGLETON_TYPE TRUE)
set_source_files_properties(StyleSheets.qml PROPERTIES QT_QML_SINGLETON_TYPE TRUE)

qt_add_executable(sketch src/app/main.cpp src/app/IndigoService.h src/app/IndigoServiceInternal.h src/app/IndigoService.cpp src/app/IndigoServiceAnalysis.cpp src/app/IndigoServiceBatch.cpp src/app/IndigoServiceScaffold.cpp src/app/IndigoServiceBio.cpp src/app/ImagoService.h src/app/ImagoService.cpp src/v8_process.h src/v8_process.cpp src/app/FileIO.h src/app/PlacementEngines.h src/app/PlacementEngines.cpp src/app/PlacementPreviewManager.h src/app/PlacementPreviewManager.cpp src/app/AppController.h src/app/AppController.cpp src/app/DocumentManager.h src/app/DocumentManager.cpp src/app/molecule/SettingsService.h src/app/molecule/SettingsService.cpp src/app/render/ExportManager.h src/app/render/ExportManager.cpp src/app/ms/SpectrumPlotItem.h src/app/ms/SpectrumPlotItem.cpp src/app/ms/SpectrumPlotInteraction.cpp src/app/ms/MSFacade.h src/app/ms/MSFacade.cpp)
if (WIN32)
    target_sources(sketch PRIVATE src/app/app_icon.rc)
endif()
# FusedRingOrientation/FusedRingDirectionDetector ARE actively used by IupacNamer.cpp's
# N>=3/N>=4 fused-ring numbering logic via computeAllPreferredOrientations,
# computePeripheralNumberingGeneral, detectFusedRingDirections, etc. They are correctly
# included in the sketch target's source list above and are also exercised by their
# own standalone test executables below (confirmed 2026-10-15).

# Console subsystem (the default here) ships with no embedded Windows
# manifest, so Windows falls back to DPI-Unaware and bitmap-stretches the
# whole window to match the display's scale factor -- this is what reads as
# "foggy" text/icons on any scaled display, vs. a native GUI app like Word
# which is manifest-declared Per-Monitor-V2 DPI aware and renders crisp.
# WIN32_EXECUTABLE triggers Qt's CMake tooling to embed that manifest.
# Confirmed via GetProcessDpiAwareness() against the built binary: returned
# Unaware (0) before this change. Trades away the console window (qDebug()/
# stderr no longer show in a terminal) -- run with a debugger attached, or
# temporarily comment this back out, if console output is needed.
set_target_properties(sketch PROPERTIES WIN32_EXECUTABLE TRUE)

if (UNIX AND NOT APPLE)
    set_target_properties(sketch PROPERTIES OUTPUT_NAME QtSketch)
endif()
if (APPLE)
    set_target_properties(sketch PROPERTIES
        MACOSX_BUNDLE TRUE
        OUTPUT_NAME QtSketch
        MACOSX_BUNDLE_BUNDLE_NAME QtSketch
        MACOSX_BUNDLE_GUI_IDENTIFIER org.qtsketch.app
        MACOSX_BUNDLE_SHORT_VERSION_STRING 0.1
        MACOSX_BUNDLE_BUNDLE_VERSION 1)
endif()

qt_add_qml_module(sketch
    URI Sketch.App
    VERSION 1.0
    QML_FILES
        CommandPalette.qml
        MainWindow.qml
        AppMenus.qml
        MainToolbar.qml
        dialogs/FileDialogs.qml
        dialogs/TaskDialogs.qml
        dialogs/MessageDialogs.qml
        dialogs/SettingsDialogs.qml
        ChemCanvas.qml
        MoleculeLayer.qml
        SelectionLayer.qml
        LabelLayer.qml
        ToolPanel.qml
        AtomBar.qml
        PropertyPanel.qml
        ToolOverlay.qml
        Theme.qml
        StyleSheets.qml
        PeriodicTablePopup.qml
        BiopolymerDialog.qml
        BiopolymerSequenceView.qml
        AtomPropertiesDialog.qml
        RGroupPanel.qml
        MSPanel.qml
        SdfRecordPicker.qml
        SubstructureSearchPopup.qml

        components/FocusRing.qml
        components/IconCell.qml
        components/FlyoutToolButton.qml
        components/ThumbnailGridItem.qml
        components/StatusPlaceholder.qml
        components/PopupHeader.qml
        components/AnchoredPicker.qml
        components/SegmentedControl.qml
        components/AppMenuBar.qml
        components/AppMenuBarItem.qml
        components/MenuItemRow.qml
        components/TaskDialog.qml
        components/PreviewCanvas.qml

        js/Selection.js
        js/ToolLabels.js
        js/PageSizes.js
        js/RecentFiles.js
        js/ThumbnailPainter.js
    RESOURCES
        fonts/materialdesignicons-webfont.ttf
        icons/app_icon.png
        icons/app_icon_16.png
        icons/app_icon_32.png
        icons/app_icon_48.png
        icons/select.svg
        icons/erase.svg
        icons/single_bond.svg
        icons/double_bond.svg
        icons/triple_bond.svg
        icons/up_bond.svg
        icons/down_bond.svg
        icons/updown_bond.svg
        icons/benzene.svg
        icons/clear.svg
        icons/undo.svg
        icons/redo.svg
        icons/copy.svg
        icons/cut.svg
        icons/paste.svg
        icons/save.svg
        icons/open.svg
        icons/fit.svg
        icons/copy_image.svg
        icons/smiles_in.svg
        icons/biopolymer.svg
        icons/select-fragment.svg
        icons/template-0.svg
        icons/template-2.svg
        icons/template-3.svg
        icons/template-4.svg
        icons/template-5.svg
        icons/charge-plus.svg
        icons/charge-minus.svg
        icons/period-table.svg
        icons/generic-groups.svg
        icons/template-lib.svg
        icons/reaction-arrow-open-angle.svg
        icons/reaction-arrow-multitail.svg
        icons/reaction-plus.svg
        icons/reaction-map.svg
        icons/reaction-arrow-filled-triangle.svg
        icons/reaction-arrow-retrosynthetic-arrow.svg
        icons/reaction-arrow-equilibrium-filled-triangle.svg
        icons/reaction-arrow-equilibrium-filled-half-bow.svg
        icons/reaction-arrow-elliptical-arc-arrow-filled-triangle.svg
        icons/chain.svg
        icons/text.svg
        icons/template-6.svg
        icons/template-7.svg
        icons/transform-rotate.svg
        icons/transform-flip-h.svg
        icons/transform-flip-v.svg
        icons/layout.svg
        icons/arom.svg
        icons/dearom.svg
        icons/explicit-hydrogens.svg
        icons/clean.svg
        icons/analyse.svg
        icons/check.svg
        icons/rgroup-label.svg
        icons/zoom-in.svg
        icons/zoom-out.svg
        icons/file-thumbnail.svg
        icons/hand.svg
        icons/select-lasso.svg
        icons/select-ring.svg
        icons/select-chain.svg
        icons/text-numbering.svg
        icons/pyridine.svg
        icons/salts-solvents.svg
        icons/add-image.svg
        icons/search.svg
)

target_link_libraries(sketch PRIVATE Qt6::Core Qt6::Gui Qt6::Qml Qt6::Quick Qt6::QuickControls2 Qt6::Concurrent Qt6::Svg Qt6::SvgWidgets molecule_model iupac_naming ms_engine
)

# Shipped-binary runtime perf: -O2, scoped to only this target (test executables stay
# unoptimized for fast rebuilds -- see note above CheckIPOSupported). LTO was tried here
# too (INTERPROCEDURAL_OPTIMIZATION) but this MinGW toolchain's ar.exe can't handle the
# LTO plugin objects ("COFF object format mismatch" / "plugin needed to handle lto
# object") -- dropped rather than fight the toolchain for a "cheap win" task.
target_compile_options(sketch PRIVATE
    $<$<CXX_COMPILER_ID:MSVC>:$<$<NOT:$<CONFIG:Debug>>:/O2>>
    $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-O2>
)

target_precompile_headers(sketch PRIVATE
    <QtCore/QtCore>
    <QtGui/QtGui>
    <QtQml/QtQml>
    <QtQuick/QtQuick>
    <QtConcurrent/QtConcurrent>
)


# Indigo C++ integration
target_compile_definitions(sketch PRIVATE QTSKETCH_HAS_IMAGO=${QTSKETCH_HAS_IMAGO})
target_include_directories(sketch PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app/molecule
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app/render
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app/ms
    ${CMAKE_CURRENT_SOURCE_DIR}/build/vcpkg_installed/x64-mingw-dynamic/include
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo-inchi
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo-renderer
    ${IMAGO_INCLUDE_DIR}
)

target_link_libraries(sketch PRIVATE ${INDIGO_LIB} ${INDIGO_INCHI_LIB} ${INDIGO_RENDERER_LIB} ${IMAGO_LIB})

if (INDIGO_RUNTIME_FILES)
    add_custom_command(TARGET sketch POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${INDIGO_RUNTIME_FILES}
            $<TARGET_FILE_DIR:sketch>
    )
endif()

# Deploy Qt6's own DLLs/plugins next to sketch.exe on every build, so the exe
# runs standalone (double-click, no Qt on PATH needed) instead of only via
# run_sketch.bat's PATH trick. windeployqt lives next to qmake in the same
# Qt install CMake already found.
if (WIN32)
    get_target_property(QTSKETCH_QMAKE_EXE Qt6::qmake IMPORTED_LOCATION)
    get_filename_component(QTSKETCH_QT_BIN_DIR "${QTSKETCH_QMAKE_EXE}" DIRECTORY)
    find_program(QTSKETCH_WINDEPLOYQT windeployqt HINTS "${QTSKETCH_QT_BIN_DIR}")
    if (QTSKETCH_WINDEPLOYQT)
        if (MSVC)
            add_custom_command(TARGET sketch POST_BUILD
                COMMAND "${QTSKETCH_WINDEPLOYQT}" --qmldir "${CMAKE_CURRENT_SOURCE_DIR}" $<TARGET_FILE:sketch>
                COMMAND ${CMAKE_COMMAND} -E make_directory $<TARGET_FILE_DIR:sketch>/platforms
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    "${QTSKETCH_QT_BIN_DIR}/../plugins/platforms/$<IF:$<CONFIG:Debug>,qoffscreend.dll,qoffscreen.dll>"
                    "$<TARGET_FILE_DIR:sketch>/platforms/$<IF:$<CONFIG:Debug>,qoffscreend.dll,qoffscreen.dll>"
                COMMENT "Deploying Qt6 DLLs next to sketch.exe (MSVC)"
            )
        else()
            get_filename_component(QTSKETCH_COMPILER_BIN_DIR "${CMAKE_CXX_COMPILER}" DIRECTORY)
            add_custom_command(TARGET sketch POST_BUILD
                # --no-compiler-runtime: windeployqt's own libstdc++-6.dll/
                # libgcc_s_seh-1.dll/libwinpthread-1.dll come from Qt's bundled
                # MinGW toolchain, not CMAKE_CXX_COMPILER's (C:/mingw64). Those
                # versions mismatch (confirmed: different hash/date, missing
                # exports like nanosleep64) what indigo.dll/imago.dll were built
                # against and actually need, and Windows resolves same-named
                # DLLs from this directory before PATH - so letting windeployqt
                # overwrite them here breaks Imago at runtime. Copy the correct
                # ones from the real compiler's own bin dir instead, below.
                COMMAND "${QTSKETCH_WINDEPLOYQT}" --no-compiler-runtime --qmldir "${CMAKE_CURRENT_SOURCE_DIR}" $<TARGET_FILE:sketch>
                # windeployqt only deploys the "windows" platform plugin sketch.exe
                # itself needs. Test executables living in this same flat build/
                # dir use QT_QPA_PLATFORM=offscreen and, once Qt DLLs are bundled
                # here, resolve their platform plugin from this directory too
                # (Windows DLL search favors the local dir over Qt's own install) -
                # so without this, deploying Qt for sketch.exe breaks every other
                # Qt-based test binary's offscreen run.
                COMMAND ${CMAKE_COMMAND} -E make_directory $<TARGET_FILE_DIR:sketch>/platforms
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    "${QTSKETCH_QT_BIN_DIR}/../plugins/platforms/qoffscreen.dll"
                    "$<TARGET_FILE_DIR:sketch>/platforms/qoffscreen.dll"
                COMMAND ${CMAKE_COMMAND} -E copy_if_different
                    "${QTSKETCH_COMPILER_BIN_DIR}/libstdc++-6.dll"
                    "${QTSKETCH_COMPILER_BIN_DIR}/libgcc_s_seh-1.dll"
                    "${QTSKETCH_COMPILER_BIN_DIR}/libwinpthread-1.dll"
                    $<TARGET_FILE_DIR:sketch>
                COMMENT "Deploying Qt6 DLLs next to sketch.exe"
            )
        endif()
    else()
        message(WARNING "windeployqt not found next to qmake - sketch.exe won't have Qt6 DLLs bundled")
    endif()
    add_custom_command(TARGET sketch POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E make_directory
            $<TARGET_FILE_DIR:sketch>/indigo/data/molecules/basic
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            ${CMAKE_CURRENT_SOURCE_DIR}/assets/monomer_library.ket
            $<TARGET_FILE_DIR:sketch>/indigo/data/molecules/basic/monomer_library.ket
        COMMAND ${CMAKE_COMMAND} -E copy_directory
            ${CMAKE_CURRENT_SOURCE_DIR}/templates
            $<TARGET_FILE_DIR:sketch>/templates
    )
endif()

add_custom_command(TARGET sketch POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory
        ${CMAKE_CURRENT_SOURCE_DIR}/indigo/data/molecules/basic
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        ${CMAKE_CURRENT_SOURCE_DIR}/assets/monomer_library.ket
        ${CMAKE_CURRENT_SOURCE_DIR}/indigo/data/molecules/basic/monomer_library.ket
)

# Shared unoptimized static library for IUPAC tests and CLI drivers so
# IupacNamer.cpp and its helper modules compile once instead of 7x during dev/test builds.
# The shipped app target (sketch) continues linking iupac_naming (-O2) below.
add_library(iupac_naming_dev STATIC
    ${IUPAC_NAMING_SOURCES}
    src/app/BondStereoPerceptionInternal.h
    src/app/BondStereoPerception.h
    src/app/BondStereoPerception.cpp
    src/app/BondStereoPerceptionGraph.cpp
    src/app/BondStereoPerceptionCip.cpp
    src/app/BondStereoPerceptionCost.cpp
)
target_include_directories(iupac_naming_dev PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo-inchi
)
target_link_libraries(iupac_naming_dev PUBLIC Qt6::Core ${INDIGO_LIB} ${INDIGO_INCHI_LIB})

qt_add_executable(iupac_namer_test tests/iupac_namer_test.cpp)
target_link_libraries(iupac_namer_test PRIVATE iupac_naming_dev)

enable_testing()
add_test(NAME iupac_namer_test COMMAND iupac_namer_test)

# Golden-data regression test (Task A/B)
qt_add_executable(iupac_golden_test tests/iupac_golden_test.cpp tools/iupac/AtomOrderRandomizer.h tools/iupac/AtomOrderRandomizer.cpp)
target_compile_definitions(iupac_golden_test PRIVATE SKETCH_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
target_include_directories(iupac_golden_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools/iupac)
target_link_libraries(iupac_golden_test PRIVATE iupac_naming_dev)
add_test(NAME iupac_golden_test COMMAND iupac_golden_test)

# Atom order randomization tool (Task A/B)
qt_add_executable(randomize_atom_order tools/iupac/randomize_atom_order.cpp tools/iupac/AtomOrderRandomizer.h tools/iupac/AtomOrderRandomizer.cpp)
target_include_directories(randomize_atom_order PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tools/iupac)
target_link_libraries(randomize_atom_order PRIVATE iupac_naming_dev)

qt_add_executable(smiles_driver_v72 tools/iupac/smiles_driver.cpp)
target_link_libraries(smiles_driver_v72 PRIVATE iupac_naming_dev)

qt_add_executable(fused_ring_orientation_test tests/fused_ring_orientation_test.cpp src/app/FusedRingOrientation.h src/app/FusedRingOrientation.cpp src/app/FusedSystemTopology.h src/app/FusedSystemTopology.cpp)
target_include_directories(fused_ring_orientation_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(fused_ring_orientation_test PRIVATE Qt6::Core)
add_test(NAME fused_ring_orientation_test COMMAND fused_ring_orientation_test)

qt_add_executable(fused_ring_direction_detector_test tests/fused_ring_direction_detector_test.cpp src/app/FusedRingDirectionDetector.h src/app/FusedRingDirectionDetector.cpp src/app/FusedRingOrientation.h src/app/FusedRingOrientation.cpp src/app/FusedSystemTopology.h src/app/FusedSystemTopology.cpp)
target_include_directories(fused_ring_direction_detector_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
)
target_link_libraries(fused_ring_direction_detector_test PRIVATE Qt6::Core ${INDIGO_LIB})
add_test(NAME fused_ring_direction_detector_test COMMAND fused_ring_direction_detector_test)

qt_add_executable(fused_system_topology_test tests/fused_system_topology_test.cpp src/app/FusedSystemTopology.h src/app/FusedSystemTopology.cpp)
target_include_directories(fused_system_topology_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
)
target_link_libraries(fused_system_topology_test PRIVATE Qt6::Core ${INDIGO_LIB})
add_test(NAME fused_system_topology_test COMMAND fused_system_topology_test)

qt_add_executable(peripheral_numbering_test tests/peripheral_numbering_test.cpp src/app/PeripheralNumbering.h src/app/PeripheralNumbering.cpp src/app/SystemLocant.h src/app/FusedRingOrientation.h src/app/FusedRingOrientation.cpp src/app/FusedRingDirectionDetector.h src/app/FusedRingDirectionDetector.cpp src/app/FusedSystemTopology.h src/app/FusedSystemTopology.cpp src/app/NamingTrace.h src/app/NamingTrace.cpp)
target_include_directories(peripheral_numbering_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
)
target_link_libraries(peripheral_numbering_test PRIVATE Qt6::Core ${INDIGO_LIB})
add_test(NAME peripheral_numbering_test COMMAND peripheral_numbering_test)

qt_add_executable(naming_validation_test tests/naming_validation_test.cpp src/app/NamingValidation.h src/app/NamingValidation.cpp src/app/FusedRingOrientation.h src/app/FusedRingOrientation.cpp src/app/FusedSystemTopology.h src/app/FusedSystemTopology.cpp src/app/NamingTypes.h)
target_include_directories(naming_validation_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(naming_validation_test PRIVATE Qt6::Core)
add_test(NAME naming_validation_test COMMAND naming_validation_test)

qt_add_executable(system_locant_test tests/system_locant_test.cpp src/app/SystemLocant.h)
target_include_directories(system_locant_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(system_locant_test PRIVATE Qt6::Core)
add_test(NAME system_locant_test COMMAND system_locant_test)

qt_add_executable(fusion_construction_test tests/fusion_construction_test.cpp)
target_link_libraries(fusion_construction_test PRIVATE iupac_naming_dev)
add_test(NAME fusion_construction_test COMMAND fusion_construction_test)

qt_add_executable(retained_ring_registry_test tests/retained_ring_registry_test.cpp)
target_link_libraries(retained_ring_registry_test PRIVATE iupac_naming_dev)
add_test(NAME retained_ring_registry_test COMMAND retained_ring_registry_test)

qt_add_executable(retained_ring_matcher_test tests/retained_ring_matcher_test.cpp)
target_link_libraries(retained_ring_matcher_test PRIVATE iupac_naming_dev)
add_test(NAME retained_ring_matcher_test COMMAND retained_ring_matcher_test)

add_library(iupac_naming STATIC ${IUPAC_NAMING_SOURCES})
target_include_directories(iupac_naming PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/build/vcpkg_installed/x64-mingw-dynamic/include
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo-inchi
)
target_link_libraries(iupac_naming PUBLIC Qt6::Core molecule_model ${INDIGO_LIB} ${INDIGO_INCHI_LIB})
target_compile_options(iupac_naming PRIVATE
    $<$<CXX_COMPILER_ID:MSVC>:$<$<NOT:$<CONFIG:Debug>>:/O2>>
    $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-O2>
)

add_library(molecule_model STATIC
    src/app/molecule/ExtensionData.h
    src/app/molecule/MoleculeSnapshot.h
    src/app/molecule/SelectionState.h
    src/app/molecule/EditCommand.h
    src/app/molecule/EditableMolecule.h
    src/app/molecule/EditableMolecule.cpp
    src/app/molecule/DocumentState.h
    src/app/molecule/DocumentState.cpp
    src/app/molecule/TemplateLibrary.h
    src/app/molecule/TemplateLibrary.cpp
    src/app/molecule/ElementData.h
    src/app/molecule/RenderPrimitives.h
    src/app/molecule/RenderPrimitives.cpp
    src/app/molecule/SdfBatch.h
    src/app/molecule/SdfBatch.cpp
    src/app/molecule/ClipboardPreview.h
    src/app/molecule/ClipboardPreview.cpp
    src/app/molecule/BiopolymerSequenceView.h
    src/app/molecule/BiopolymerSequenceView.cpp
    src/app/molecule/DrawingStyle.h
    src/app/molecule/DrawingStyle.cpp
    src/app/molecule/PageSettings.h
    src/app/molecule/PageSettings.cpp
    src/app/molecule/ProjectFile.h
    src/app/molecule/ProjectFile.cpp
    src/app/molecule/BiopolymerEditCommands.h
    src/app/molecule/BiopolymerEditCommands.cpp
    src/app/molecule/BiopolymerEditCommandWrapper.h
    src/app/molecule/BiopolymerEditCommandWrapper.cpp
    src/app/molecule/BiopolymerImportSession.h
    src/app/molecule/BiopolymerImportSession.cpp
    src/app/molecule/BiopolymerImportCommands.h
    src/app/molecule/BiopolymerImportCommands.cpp
    src/app/molecule/BiopolymerState.h
    src/app/molecule/BiopolymerState.cpp
    src/app/molecule/BiopolymerWorkspace.h
    src/app/molecule/BiopolymerWorkspace.cpp
    src/app/molecule/BiopolymerExportSession.h
    src/app/molecule/BiopolymerExportSession.cpp
    src/app/molecule/BiopolymerExportCommands.h
    src/app/molecule/BiopolymerExportCommands.cpp
    src/app/molecule/BiopolymerModification.h
    src/app/molecule/BiopolymerModification.cpp
    src/app/molecule/BiopolymerTerminal.h
    src/app/molecule/BiopolymerTerminal.cpp
    src/app/molecule/BiopolymerConnectionExtended.h
    src/app/molecule/BiopolymerConnectionExtended.cpp
    src/app/molecule/BiopolymerTerminalCommands.h
    src/app/molecule/BiopolymerTerminalCommands.cpp
    src/app/molecule/BiopolymerVectorExport.h
    src/app/molecule/BiopolymerVectorExport.cpp
    src/app/molecule/BiopolymerPerformanceBenchmark.h
    src/app/molecule/BiopolymerPerformanceBenchmark.cpp
    src/app/molecule/BiopolymerAsyncOperations.h
    src/app/molecule/BiopolymerAsyncOperations.cpp
    src/app/molecule/IndigoMonomerAdapter.h
    src/app/molecule/IndigoMonomerAdapter.cpp
    src/app/render/RenderScene.h
    src/app/render/RenderScene.cpp
    src/app/render/Exporter.h
    src/app/render/Exporter.cpp
    src/app/molecule/RenderPrimitivesToVariant.h
    src/app/molecule/RenderPrimitivesToVariant.cpp
    src/app/BondAngleSuggester.h
    src/app/BondAngleSuggester.cpp
    src/app/BondStereoPerceptionInternal.h
    src/app/BondStereoPerception.h
    src/app/BondStereoPerception.cpp
    src/app/BondStereoPerceptionGraph.cpp
    src/app/BondStereoPerceptionCip.cpp
    src/app/BondStereoPerceptionCost.cpp
    src/app/PlacementUtils.h
    src/app/PlacementUtils.cpp
    src/app/PlacementCleanup.h
    src/app/PlacementCleanup.cpp
)
target_include_directories(molecule_model PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo-renderer
)
target_link_libraries(molecule_model PUBLIC Qt6::Core Qt6::Gui Qt6::Svg Qt6::Concurrent ${INDIGO_LIB} ${INDIGO_RENDERER_LIB})

# Fewer, larger TUs to compile (no optimization-level change, so this is a pure build-time
# win with no effect on the test executables that link this library unoptimized).
set_target_properties(molecule_model PROPERTIES UNITY_BUILD ON)

# This library is linked into sketch (the shipped app) as well as several test
# executables below; give it the same -O2 as sketch (LTO dropped, see note on the
# sketch target above -- this MinGW toolchain's ar.exe can't handle it).
target_compile_options(molecule_model PRIVATE
    $<$<CXX_COMPILER_ID:MSVC>:$<$<NOT:$<CONFIG:Debug>>:/O2>>
    $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-O2>
)

target_precompile_headers(molecule_model PRIVATE <QtCore/QtCore>)

qt_add_executable(editable_molecule_test tests/editable_molecule_test.cpp)
target_link_libraries(editable_molecule_test PRIVATE molecule_model)
target_compile_definitions(editable_molecule_test PRIVATE SKETCH_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME editable_molecule_test COMMAND editable_molecule_test)

qt_add_executable(placement_engines_test tests/placement_engines_test.cpp src/app/PlacementEngines.h src/app/PlacementEngines.cpp)
target_include_directories(placement_engines_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(placement_engines_test PRIVATE molecule_model)
add_test(NAME placement_engines_test COMMAND placement_engines_test)

# ProjectFile test
qt_add_executable(project_file_test tests/project_file_test.cpp)
target_include_directories(project_file_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(project_file_test PRIVATE Qt6::Core Qt6::Gui Qt6::Qml molecule_model)
add_test(NAME project_file_test COMMAND project_file_test)

# SettingsService test
qt_add_executable(settings_service_test tests/settings_service_test.cpp src/app/molecule/SettingsService.h src/app/molecule/SettingsService.cpp)
target_include_directories(settings_service_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(settings_service_test PRIVATE Qt6::Core Qt6::Gui Qt6::Test molecule_model)
add_test(NAME settings_service_test COMMAND settings_service_test)

# RenderScene test
qt_add_executable(render_scene_test tests/render_scene_test.cpp)
target_include_directories(render_scene_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(render_scene_test PRIVATE Qt6::Core Qt6::Gui molecule_model)
add_test(NAME render_scene_test COMMAND render_scene_test)

# ExportManager test
qt_add_executable(export_manager_test tests/export_manager_test.cpp src/app/render/ExportManager.h src/app/render/ExportManager.cpp)
target_include_directories(export_manager_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(export_manager_test PRIVATE Qt6::Core Qt6::Gui Qt6::Qml Qt6::Svg Qt6::Test molecule_model)
add_test(NAME export_manager_test COMMAND export_manager_test)

qt_add_executable(bond_angle_suggester_test tests/bond_angle_suggester_test.cpp src/app/BondAngleSuggester.h src/app/BondAngleSuggester.cpp)
target_include_directories(bond_angle_suggester_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
)
target_link_libraries(bond_angle_suggester_test PRIVATE Qt6::Core)
add_test(NAME bond_angle_suggester_test COMMAND bond_angle_suggester_test)

qt_add_executable(bio_input_guards_test tests/bio_input_guards_test.cpp src/app/BioInputGuards.h)
target_include_directories(bio_input_guards_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/app)
target_link_libraries(bio_input_guards_test PRIVATE Qt6::Core)
add_test(NAME bio_input_guards_test COMMAND bio_input_guards_test)

qt_add_executable(document_state_test tests/document_state_test.cpp)
target_link_libraries(document_state_test PRIVATE molecule_model)
target_compile_definitions(document_state_test PRIVATE SKETCH_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME document_state_test COMMAND document_state_test)

qt_add_executable(render_primitives_test tests/render_primitives_test.cpp)
target_link_libraries(render_primitives_test PRIVATE molecule_model)
target_compile_definitions(render_primitives_test PRIVATE SKETCH_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME render_primitives_test COMMAND render_primitives_test)

qt_add_executable(sdf_batch_test tests/sdf_batch_test.cpp)
target_link_libraries(sdf_batch_test PRIVATE molecule_model)
target_compile_definitions(sdf_batch_test PRIVATE SKETCH_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME sdf_batch_test COMMAND sdf_batch_test)

qt_add_executable(clipboard_preview_test tests/clipboard_preview_test.cpp)
target_link_libraries(clipboard_preview_test PRIVATE molecule_model)
target_compile_definitions(clipboard_preview_test PRIVATE SKETCH_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
add_test(NAME clipboard_preview_test COMMAND clipboard_preview_test)

qt_add_executable(biopolymer_sequence_view_test tests/biopolymer_sequence_view_test.cpp)
target_link_libraries(biopolymer_sequence_view_test PRIVATE molecule_model)
add_test(NAME biopolymer_sequence_view_test COMMAND biopolymer_sequence_view_test)

qt_add_executable(biopolymer_state_test tests/biopolymer_state_test.cpp)
target_include_directories(biopolymer_state_test PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src/app/molecule)
target_link_libraries(biopolymer_state_test PRIVATE Qt6::Core Qt6::Gui Qt6::Test molecule_model)
add_test(NAME biopolymer_state_test COMMAND biopolymer_state_test)

qt_add_executable(imago_service_test tests/imago_service_test.cpp src/app/ImagoService.h src/app/ImagoService.cpp)
target_compile_definitions(imago_service_test PRIVATE QTSKETCH_HAS_IMAGO=${QTSKETCH_HAS_IMAGO})
target_include_directories(imago_service_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
    ${IMAGO_INCLUDE_DIR}
)
target_link_libraries(imago_service_test PRIVATE Qt6::Core Qt6::Gui Qt6::Qml Qt6::Concurrent ${INDIGO_LIB} ${IMAGO_LIB})
add_test(NAME imago_service_test COMMAND imago_service_test)

qt_add_executable(imago_service_stub_test tests/imago_service_test.cpp src/app/ImagoService.h src/app/ImagoService.cpp)
target_compile_definitions(imago_service_stub_test PRIVATE QTSKETCH_HAS_IMAGO=0)
target_include_directories(imago_service_stub_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
)
target_link_libraries(imago_service_stub_test PRIVATE Qt6::Core Qt6::Gui Qt6::Qml Qt6::Concurrent ${INDIGO_LIB})
add_test(NAME imago_service_stub_test COMMAND imago_service_stub_test)

qt_add_executable(indigo_service_test tests/indigo_service_test.cpp src/app/IndigoService.h src/app/IndigoServiceInternal.h src/app/IndigoService.cpp src/app/IndigoServiceAnalysis.cpp src/app/IndigoServiceBatch.cpp src/app/IndigoServiceScaffold.cpp src/app/IndigoServiceBio.cpp)
target_include_directories(indigo_service_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app/molecule
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo-inchi
    ${CMAKE_CURRENT_SOURCE_DIR}/indigo/api/c/indigo-renderer
)
target_link_libraries(indigo_service_test PRIVATE Qt6::Core Qt6::Gui Qt6::Qml Qt6::Concurrent molecule_model iupac_naming
    ${INDIGO_LIB} ${INDIGO_INCHI_LIB} ${INDIGO_RENDERER_LIB})
add_test(NAME indigo_service_test COMMAND indigo_service_test WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

qt_add_executable(ui_logic_test tests/ui_logic_test.cpp)
target_compile_definitions(ui_logic_test PRIVATE SKETCH_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(ui_logic_test PRIVATE Qt6::Core Qt6::Qml)
add_test(NAME ui_logic_test COMMAND ui_logic_test)

qt_add_executable(render_primitives_to_variant_test tests/render_primitives_to_variant_test.cpp)
target_link_libraries(render_primitives_to_variant_test PRIVATE molecule_model)
add_test(NAME render_primitives_to_variant_test COMMAND render_primitives_to_variant_test)

find_package(ZLIB QUIET)
if(TARGET ZLIB::ZLIB)
    set(QTSKETCH_ZLIB_TARGET ZLIB::ZLIB)
else()
    # Vendored zlib (used by ms_engine's mzML gzip codec) - built from source into
    # zlib/build_mingw; same "kept on disk, not in history" treatment as indigo/
    # and imago/ above. See THIRD-PARTY-NOTICES.md - source: https://github.com/madler/zlib
    #
    # Note: deliberately not falling back to Qt's find_package(WrapZLIB) here -
    # its FindWrapZLIB.cmake calls message(FATAL_ERROR) whenever Qt6BundledZLIB
    # isn't installed, ignoring QUIET. Qt6BundledZLIB is a private target only
    # present when Qt itself was built with -qt-zlib, which no standard binary
    # Qt distribution (including this project's own Qt 6.11.1 mingw_64 install)
    # ships, so that fallback can never succeed and would hard-fail configure.
    if(MSVC)
        set(ZLIB_BUILD_INC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc)
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc/Release/zlibstatic.lib")
            set(ZLIB_LIBRARY ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc/Release/zlibstatic.lib)
        elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc/Debug/zlibstaticd.lib")
            set(ZLIB_LIBRARY ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc/Debug/zlibstaticd.lib)
        else()
            set(ZLIB_LIBRARY ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc/zlibstatic.lib)
        endif()
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc/Debug/zlibstaticd.lib")
            set(ZLIB_LIBRARY_DEBUG ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_msvc/Debug/zlibstaticd.lib)
        endif()
    elseif(WIN32)
        set(ZLIB_BUILD_INC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_mingw)
        set(ZLIB_LIBRARY ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_mingw/libzlibstatic.a)
    else()
        set(ZLIB_BUILD_INC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_mingw)
        set(ZLIB_LIBRARY ${CMAKE_CURRENT_SOURCE_DIR}/zlib/build_mingw/libz.a)
    endif()
    if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/zlib/zlib.h" OR NOT EXISTS "${ZLIB_LIBRARY}")
        message(FATAL_ERROR
            "ZLIB not found via system find_package(ZLIB) and vendored static archive '${ZLIB_LIBRARY}' "
            "(with '${CMAKE_CURRENT_SOURCE_DIR}/zlib/zlib.h') is missing. Install system zlib (or pass -DZLIB_ROOT=...) "
            "or build https://github.com/madler/zlib into zlib/build_mingw (MinGW) or zlib/build_msvc (MSVC).")
    endif()
    add_library(ZLIB::ZLIB STATIC IMPORTED)
    set_target_properties(ZLIB::ZLIB PROPERTIES
        IMPORTED_LOCATION "${ZLIB_LIBRARY}"
        INTERFACE_INCLUDE_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/zlib;${ZLIB_BUILD_INC_DIR}"
    )
    if(DEFINED ZLIB_LIBRARY_DEBUG)
        set_target_properties(ZLIB::ZLIB PROPERTIES IMPORTED_LOCATION_DEBUG "${ZLIB_LIBRARY_DEBUG}")
    endif()
    set(QTSKETCH_ZLIB_TARGET ZLIB::ZLIB)
endif()
add_library(ms_engine STATIC
    src/app/ms/MSTypes.h
    src/app/ms/MzmlBinaryCodec.h
    src/app/ms/MzmlBinaryCodec.cpp
    src/app/ms/MzmlCvHelpers.h
    src/app/ms/MzmlCvHelpers.cpp
    src/app/ms/MzmlReader.h
    src/app/ms/MzmlReader.cpp
    src/app/ms/MzmlWriter.h
    src/app/ms/MzmlWriter.cpp
    src/app/ms/MzmlWriterSupport.h
    src/app/ms/MzmlWriterSupport.cpp
    src/app/ms/MgfReader.h
    src/app/ms/MgfReader.cpp
    src/app/ms/DtaReader.h
    src/app/ms/DtaReader.cpp
    src/app/ms/MspReader.h
    src/app/ms/MspReader.cpp
    src/app/ms/SpectrumIO.h
    src/app/ms/SpectrumIO.cpp
)
target_include_directories(ms_engine PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app/ms
)
target_link_libraries(ms_engine PUBLIC Qt6::Core PRIVATE ${QTSKETCH_ZLIB_TARGET})
target_compile_options(ms_engine PRIVATE
    $<$<CXX_COMPILER_ID:MSVC>:$<$<NOT:$<CONFIG:Debug>>:/O2>>
    $<$<NOT:$<CXX_COMPILER_ID:MSVC>>:-O2>
)

qt_add_executable(ms_spectrum_io_test
    tests/ms_spectrum_io_test.cpp
    src/app/ms/SpectrumPlotItem.h
    src/app/ms/SpectrumPlotItem.cpp
    src/app/ms/SpectrumPlotInteraction.cpp
    src/app/ms/MSFacade.h
    src/app/ms/MSFacade.cpp
)
target_include_directories(ms_spectrum_io_test PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app
    ${CMAKE_CURRENT_SOURCE_DIR}/src/app/ms
)
target_link_libraries(ms_spectrum_io_test PRIVATE Qt6::Core Qt6::Gui Qt6::Qml Qt6::Quick Qt6::Concurrent Qt6::Test ms_engine)
add_test(NAME ms_spectrum_io_test COMMAND ms_spectrum_io_test)

find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    add_test(
        NAME static_ui_checks
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/ui/static_checks.py"
    )
endif()

