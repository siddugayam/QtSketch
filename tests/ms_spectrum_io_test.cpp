#include "DtaReader.h"
#include "MSFacade.h"
#include "MgfReader.h"
#include "MspReader.h"
#include "MzmlBinaryCodec.h"
#include "MzmlReader.h"
#include "MzmlWriter.h"
#include "SpectrumIO.h"
#include "SpectrumPlotItem.h"

#include <QCryptographicHash>
#include <QEventLoop>
#include <QFile>
#include <QGuiApplication>
#include <QImage>
#include <QPainter>
#include <QTemporaryDir>
#include <QTimer>
#include <QUrl>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <limits>

static int g_pass = 0;
static int g_fail = 0;

#define CHECK(cond, msg) do { \
    if (cond) { \
        ++g_pass; \
        std::printf("[PASS] %s\n", msg); \
    } else { \
        ++g_fail; \
        std::fprintf(stderr, "[FAIL] %s (line %d)\n", msg, __LINE__); \
    } \
} while (0)

static bool anyContainsWarning(const QStringList& list, const QString& needle) {
    for (const QString& s : list) {
        if (s.contains(needle)) return true;
    }
    return false;
}

static QByteArray makeRawFloatBytes(const std::vector<double>& vals, bool f64, bool zlib) {
    return ms::MzmlBinaryCodec::encodeBase64Floats(vals, f64, zlib);
}

static void test_mzmlEncodingsAndRefParamGroups() {
    std::printf("--- Test 1: mzML 1.1 32/64-bit + uncompressed/zlib + referenceableParamGroupRef ---\n");
    const std::vector<double> mzs1 = {100.0508, 149.0233, 279.1591};
    const std::vector<double> ints1 = {1250.0, 98500.0, 44200.0};

    // Profile spectrum with 250 samples
    std::vector<double> profMz(250);
    std::vector<double> profInt(250);
    for (size_t i = 0; i < 250; ++i) {
        const double x = 150.0 + static_cast<double>(i) * 0.01;
        profMz[i] = x;
        const double d = (x - 151.25) / 0.05;
        profInt[i] = 50000.0 * std::exp(-0.5 * d * d);
    }

    const QByteArray s0MzB64 = makeRawFloatBytes(profMz, true, true);   // 64-bit zlib via refGroup
    const QByteArray s0IntB64 = makeRawFloatBytes(profInt, false, true); // 32-bit zlib
    const QByteArray s1MzB64 = makeRawFloatBytes(mzs1, false, false);   // 32-bit uncompressed
    const QByteArray s1IntB64 = makeRawFloatBytes(ints1, true, false);  // 64-bit uncompressed

    const QByteArray xml = QByteArrayLiteral(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
        "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" id=\"openms_ref_test\" version=\"1.1.0\">\n"
        "  <referenceableParamGroupList count=\"1\">\n"
        "    <referenceableParamGroup id=\"mz64zlib\">\n"
        "      <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/>\n"
        "      <cvParam cvRef=\"MS\" accession=\"MS:1000574\" name=\"zlib compression\" value=\"\"/>\n"
        "    </referenceableParamGroup>\n"
        "  </referenceableParamGroupList>\n"
        "  <softwareList count=\"1\">\n"
        "    <software id=\"OpenMS\" version=\"3.1.0\">\n"
        "      <cvParam cvRef=\"MS\" accession=\"MS:1000756\" name=\"FileConverter\" value=\"\"/>\n"
        "    </software>\n"
        "  </softwareList>\n"
        "  <instrumentConfigurationList count=\"1\">\n"
        "    <instrumentConfiguration id=\"IC1\">\n"
        "      <cvParam cvRef=\"MS\" accession=\"MS:1001911\" name=\"Q Exactive\" value=\"\"/>\n"
        "    </instrumentConfiguration>\n"
        "  </instrumentConfigurationList>\n"
        "  <run id=\"run1\" defaultInstrumentConfigurationRef=\"IC1\">\n"
        "    <spectrumList count=\"2\" defaultDataProcessingRef=\"dp1\">\n"
        "      <spectrum index=\"0\" id=\"controllerType=0 controllerNumber=1 scan=10\" defaultArrayLength=\"250\">\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/>\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000128\" name=\"profile spectrum\" value=\"\"/>\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000130\" name=\"positive scan\" value=\"\"/>\n"
        "        <scanList count=\"1\">\n"
        "          <scan>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"2.5\" unitCvRef=\"UO\" unitAccession=\"UO:0000031\" unitName=\"minute\"/>\n"
        "          </scan>\n"
        "        </scanList>\n"
        "        <binaryDataArrayList count=\"2\">\n"
        "          <binaryDataArray>\n"
        "            <referenceableParamGroupRef ref=\"mz64zlib\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\" value=\"\"/>\n"
        "            <binary>") + s0MzB64 + QByteArrayLiteral("</binary>\n"
        "          </binaryDataArray>\n"
        "          <binaryDataArray>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000521\" name=\"32-bit float\" value=\"\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000574\" name=\"zlib compression\" value=\"\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\" value=\"\"/>\n"
        "            <binary>") + s0IntB64 + QByteArrayLiteral("</binary>\n"
        "          </binaryDataArray>\n"
        "        </binaryDataArrayList>\n"
        "      </spectrum>\n"
        "      <spectrum index=\"1\" id=\"controllerType=0 controllerNumber=1 scan=11\" defaultArrayLength=\"3\">\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"2\"/>\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000127\" name=\"centroid spectrum\" value=\"\"/>\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000129\" name=\"negative scan\" value=\"\"/>\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000796\" name=\"spectrum title\" value=\"Phthalate MS2\"/>\n"
        "        <scanList count=\"1\">\n"
        "          <scan>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000016\" name=\"scan start time\" value=\"152.4\" unitCvRef=\"UO\" unitAccession=\"UO:0000010\" unitName=\"second\"/>\n"
        "          </scan>\n"
        "        </scanList>\n"
        "        <precursorList count=\"1\">\n"
        "          <precursor spectrumRef=\"controllerType=0 controllerNumber=1 scan=10\">\n"
        "            <isolationWindow>\n"
        "              <cvParam cvRef=\"MS\" accession=\"MS:1000827\" name=\"isolation window target m/z\" value=\"279.16\"/>\n"
        "              <cvParam cvRef=\"MS\" accession=\"MS:1000828\" name=\"isolation window lower offset\" value=\"0.8\"/>\n"
        "              <cvParam cvRef=\"MS\" accession=\"MS:1000829\" name=\"isolation window upper offset\" value=\"0.8\"/>\n"
        "            </isolationWindow>\n"
        "            <selectedIonList count=\"1\">\n"
        "              <selectedIon>\n"
        "                <cvParam cvRef=\"MS\" accession=\"MS:1000744\" name=\"selected ion m/z\" value=\"279.1591\"/>\n"
        "                <cvParam cvRef=\"MS\" accession=\"MS:1000041\" name=\"charge state\" value=\"1\"/>\n"
        "              </selectedIon>\n"
        "            </selectedIonList>\n"
        "            <activation>\n"
        "              <cvParam cvRef=\"MS\" accession=\"MS:1000422\" name=\"beam-type collision-induced dissociation\" value=\"\"/>\n"
        "              <cvParam cvRef=\"MS\" accession=\"MS:1000045\" name=\"collision energy\" value=\"35.0\" unitCvRef=\"UO\" unitAccession=\"UO:0000266\" unitName=\"electronvolt\"/>\n"
        "            </activation>\n"
        "          </precursor>\n"
        "        </precursorList>\n"
        "        <binaryDataArrayList count=\"2\">\n"
        "          <binaryDataArray>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000521\" name=\"32-bit float\" value=\"\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\" value=\"\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\" value=\"\"/>\n"
        "            <binary>") + s1MzB64 + QByteArrayLiteral("</binary>\n"
        "          </binaryDataArray>\n"
        "          <binaryDataArray>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\" value=\"\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\" value=\"\"/>\n"
        "            <binary>") + s1IntB64 + QByteArrayLiteral("</binary>\n"
        "          </binaryDataArray>\n"
        "        </binaryDataArrayList>\n"
        "      </spectrum>\n"
        "    </spectrumList>\n"
        "  </run>\n"
        "</mzML>\n");

    const ms::MSIOResult r = ms::MzmlReader::readBytes(xml, QStringLiteral("fixture.mzML"));
    CHECK(r.ok, "MzmlReader parses multi-scan mixed-encoding mzML");
    {
        QByteArray two = xml;
        two.replace("            </activation>\n",
                    "              <cvParam cvRef=\"MS\" accession=\"MS:1000598\" name=\"electron transfer dissociation\" value=\"\"/>\n"
                    "            </activation>\n");
        const ms::MSIOResult both = ms::MzmlReader::readBytes(two, QStringLiteral("two.mzML"));
        CHECK(both.ok && both.experiment.spectra.size() == 2 && !both.experiment.spectra[1].precursors.empty()
                  && both.experiment.spectra[1].precursors[0].activationMethod == QLatin1String("HCD"),
              "the first of two dissociation methods is kept");
        CHECK(both.warnings.join(QLatin1Char(' ')).contains(QLatin1String("MS:1000598")),
              "the second dissociation method is reported, not dropped silently");
    }
    CHECK(r.experiment.spectra.size() == 2, "two spectra parsed");
    CHECK(r.experiment.instrumentModel == QLatin1String("Q Exactive"), "instrumentConfiguration parsed");
    if (r.experiment.spectra.size() == 2) {
        const auto& s0 = r.experiment.spectra[0];
        const auto& s1 = r.experiment.spectra[1];
        CHECK(s0.representation == ms::MSSpectrumRepresentation::Profile, "profile spectrum preserved as Profile");
        CHECK(s0.polarity == ms::MSPolarity::Positive, "MS1 positive polarity parsed");
        CHECK(s0.peaks.size() == 250, "250 profile points decoded via referenceableParamGroupRef + zlib");
        CHECK(std::abs(s0.retentionTimeSeconds - 150.0) < 1e-6, "minute RT converted to 150.0 seconds");

        CHECK(s1.msLevel == 2 && s1.representation == ms::MSSpectrumRepresentation::Centroid, "MS2 centroid parsed");
        CHECK(s1.polarity == ms::MSPolarity::Negative, "MS2 negative polarity parsed");
        CHECK(s1.precursors.size() == 1, "MS2 precursor parsed");
        if (!s1.precursors.empty()) {
            const auto& pr = s1.precursors[0];
            CHECK(std::abs(pr.selectedIonMz - 279.1591) < 1e-4, "selectedIon m/z parsed");
            CHECK(pr.hasChargeState && pr.chargeState == 1, "charge state parsed");
            CHECK(pr.activationMethod == QLatin1String("HCD"), "HCD activation parsed");
            CHECK(pr.hasCollisionEnergy && std::abs(pr.collisionEnergy - 35.0) < 1e-6, "collision energy 35 eV parsed");
        }
        CHECK(std::abs(s1.peaks[1].mz - 149.0233) < 1e-3 && std::abs(s1.peaks[1].intensity - 98500.0) < 1e-3,
              "32-bit m/z + 64-bit intensity uncompressed decoded accurately");
    }

    // Semantic round-trip: both indexedmzML (zlib) and non-indexed mzML (uncompressed)
    for (bool indexed : {true, false}) {
        ms::MSExportOptions opts;
        opts.indexed = indexed;
        opts.zlibCompress = indexed;
        opts.use64BitMz = true;
        opts.use64BitIntensity = !indexed;

        QByteArray outBytes;
        const ms::MSExportResult wRes = ms::MzmlWriter::writeBytes(r.experiment, outBytes, opts);
        CHECK(wRes.ok, indexed ? "MzmlWriter writes indexedmzML" : "MzmlWriter writes non-indexed mzML");
        if (indexed) {
            CHECK(outBytes.contains("<indexedmzML") && outBytes.contains("<fileChecksum>"),
                  "indexedmzML wrapper + fileChecksum emitted");
            const qsizetype csTag = outBytes.indexOf("<fileChecksum>");
            const QByteArray expectedSha = QCryptographicHash::hash(outBytes.left(csTag + 14), QCryptographicHash::Sha1).toHex();
            const QByteArray actualSha = outBytes.mid(csTag + 14, 40);
            CHECK(expectedSha == actualSha, "indexedmzML SHA-1 fileChecksum matches byte prefix");
        }

        const ms::MSIOResult rt = ms::MzmlReader::readBytes(outBytes, QStringLiteral("roundtrip.mzML"));
        CHECK(rt.ok && rt.experiment.spectra.size() == 2, "round-trip mzML parses cleanly");
        if (rt.ok && rt.experiment.spectra.size() == 2) {
            CHECK(rt.experiment.spectra[0].representation == ms::MSSpectrumRepresentation::Profile,
                  "profile spectrum remains Profile after mzML round-trip");
            CHECK(rt.experiment.spectra[0].peaks.size() == 250, "all 250 profile points survive round-trip");
            CHECK(std::abs(rt.experiment.spectra[1].precursors[0].selectedIonMz - 279.1591) < 1e-4,
                  "MS2 precursor m/z survives round-trip");
            CHECK(rt.experiment.spectra[1].precursors[0].activationMethod == QLatin1String("HCD"),
                  "MS2 activation survives round-trip");
        }
    }
}

static void test_mzmlStrictRejections() {
    std::printf("--- Test 2: mzML strict rejection of unsupported encodings and malformed arrays ---\n");

    // 1) MS-Numpress linear compression must be rejected
    const QByteArray numpressXml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"2\">"
        "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
        "<binaryDataArrayList count=\"2\">"
        "<binaryDataArray><cvParam accession=\"MS:1002312\" name=\"MS-Numpress linear prediction compression\"/>"
        "<cvParam accession=\"MS:1000514\"/><binary>AAAA</binary></binaryDataArray>"
        "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
    const auto rNumpress = ms::MzmlReader::readBytes(numpressXml);
    CHECK(!rNumpress.ok && rNumpress.error.contains(QLatin1String("Numpress")),
          "MS-Numpress encoding explicitly rejected");

    // 2) Missing intensity array when defaultArrayLength > 0
    const QByteArray missingIntXml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"1\">"
        "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
        "<binaryDataArrayList count=\"1\">"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<cvParam accession=\"MS:1000514\"/><binary>") + makeRawFloatBytes({100.0}, true, false) + QByteArrayLiteral("</binary></binaryDataArray>"
        "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
    CHECK(!ms::MzmlReader::readBytes(missingIntXml).ok,
          "spectrum missing intensity array is rejected");

    // 3) Corrupt zlib stream
    const QByteArray badZlibXml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"2\">"
        "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
        "<binaryDataArrayList count=\"2\">"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000574\"/>"
        "<cvParam accession=\"MS:1000514\"/><binary>eJxjYGBgAAAA//8=</binary></binaryDataArray>"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000574\"/>"
        "<cvParam accession=\"MS:1000515\"/><binary>eJxjYGBgAAAA//8=</binary></binaryDataArray>"
        "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
    CHECK(!ms::MzmlReader::readBytes(badZlibXml).ok,
          "truncated/mismatched zlib binaryDataArray is rejected");

    const QString oversized = QString::fromLatin1(makeRawFloatBytes(std::vector<double>(8192, 1.0), true, true));
    std::vector<double> values;
    QString error;
    for (int declaredCount : {0, 1}) {
        CHECK(!ms::MzmlBinaryCodec::decodeBase64Floats(oversized, declaredCount, ms::MzmlFloatPrecision::Float64,
                                                     ms::MzmlCompressionMode::Zlib, values, error) &&
                  error.contains(QLatin1String("length mismatch")) && values.empty(),
              "zlib output larger than the declared byte length is rejected");
    }

    // 4) Corrupt Base64
    const QByteArray badB64Xml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"1\">"
        "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
        "<binaryDataArrayList count=\"2\">"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<cvParam accession=\"MS:1000514\"/><binary>@@@NOT_BASE64@@@</binary></binaryDataArray>"
        "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
    CHECK(!ms::MzmlReader::readBytes(badB64Xml).ok,
          "malformed Base64 binaryDataArray is rejected");

    // 5) Corrupt supplementary binaryDataArray must also be rejected strictly
    const QByteArray badSuppXml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"1\">"
        "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
        "<binaryDataArrayList count=\"3\">"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<cvParam accession=\"MS:1000514\"/><binary>") + makeRawFloatBytes({100.0}, true, false) + QByteArrayLiteral("</binary></binaryDataArray>"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<cvParam accession=\"MS:1000515\"/><binary>") + makeRawFloatBytes({500.0}, true, false) + QByteArrayLiteral("</binary></binaryDataArray>"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<cvParam accession=\"MS:1000517\" name=\"signal to noise array\"/><binary>@@@CORRUPT@@@</binary></binaryDataArray>"
        "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
    {
        const auto badSuppRes = ms::MzmlReader::readBytes(badSuppXml);
        CHECK(badSuppRes.ok && badSuppRes.experiment.spectra.size() == 1 &&
                  badSuppRes.experiment.spectra[0].peaks.size() == 1 &&
                  anyContainsWarning(badSuppRes.warnings, QStringLiteral("signal to noise array")),
              "corrupt supplementary binaryDataArray is skipped with a warning; m/z and intensity still import");
    }
    // MS-Numpress on an extra array is skipped with a warning; on m/z it stays fatal (case 1).
    {
        const QByteArray numpressSuppXml = QByteArrayLiteral(
            "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
            "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"1\">"
            "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
            "<binaryDataArrayList count=\"3\">"
            "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
            "<cvParam accession=\"MS:1000514\"/><binary>") + makeRawFloatBytes({100.0}, true, false) + QByteArrayLiteral("</binary></binaryDataArray>"
            "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
            "<cvParam accession=\"MS:1000515\"/><binary>") + makeRawFloatBytes({500.0}, true, false) + QByteArrayLiteral("</binary></binaryDataArray>"
            "<binaryDataArray><cvParam accession=\"MS:1002314\" name=\"MS-Numpress short logged float compression\"/>"
            "<cvParam accession=\"MS:1000517\" name=\"signal to noise array\"/><binary>AAAA</binary></binaryDataArray>"
            "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
        const auto r = ms::MzmlReader::readBytes(numpressSuppXml);
        CHECK(r.ok && r.experiment.spectra.size() == 1 && r.experiment.spectra[0].peaks.size() == 1 &&
                  anyContainsWarning(r.warnings, QStringLiteral("MS-Numpress")),
              "MS-Numpress on a supplementary array is skipped with a warning; the spectrum still imports");
    }
    // Corrupt primary array stays strict (see badB64Xml above); unknown-role array is skipped.
    const QByteArray unknownRoleXml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"1\">"
        "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
        "<binaryDataArrayList count=\"3\">"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<cvParam accession=\"MS:1000514\"/><binary>") + makeRawFloatBytes({100.0}, true, false) + QByteArrayLiteral("</binary></binaryDataArray>"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<cvParam accession=\"MS:1000515\"/><binary>") + makeRawFloatBytes({500.0}, true, false) + QByteArrayLiteral("</binary></binaryDataArray>"
        "<binaryDataArray><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/>"
        "<binary>AAAA</binary></binaryDataArray>"
        "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
    {
        const auto unkRes = ms::MzmlReader::readBytes(unknownRoleXml);
        CHECK(unkRes.ok && unkRes.experiment.spectra.size() == 1 && unkRes.experiment.spectra[0].peaks.size() == 1 &&
                  anyContainsWarning(unkRes.warnings, QStringLiteral("array-type")),
              "binaryDataArray without an array-type CV is skipped with a warning");
    }

    // 6) Intensities exceeding float32 max round-trip losslessly via automatic 64-bit promotion
    ms::MSExperiment hugeIntExp;
    hugeIntExp.id = QStringLiteral("huge_int");
    ms::MSSpectrum hugeSpec;
    hugeSpec.id = QStringLiteral("scan=1");
    hugeSpec.peaks = {{1, 150.0, 1.0e45}};
    hugeIntExp.spectra.push_back(hugeSpec);
    ms::MSExportOptions f32Opts;
    f32Opts.use64BitIntensity = false;
    QByteArray hugeMzml;
    const auto hugeWrite = ms::MzmlWriter::writeBytes(hugeIntExp, hugeMzml, f32Opts);
    const auto hugeRead = ms::MzmlReader::readBytes(hugeMzml);
    CHECK(hugeWrite.ok && hugeRead.ok && !hugeRead.experiment.spectra.empty() &&
          std::abs(hugeRead.experiment.spectra[0].peaks[0].intensity - 1.0e45) / 1.0e45 < 1e-12,
          "peak intensity > float32 max auto-promotes to 64-bit float and round-trips cleanly");
}

static void test_mgfDtaMspAndMetadataLoss() {
    std::printf("--- Test 3: Native MGF, DTA, MSP readers + mzML export metadata-loss reporting ---\n");

    // MGF multi-scan fixture (Pyteomics / Mascot compatible)
    const QByteArray mgfBytes = QByteArrayLiteral(
        "# Global header comment\n"
        "CHARGE=2+\n"
        "COM=Pyteomics compatible test run\n\n"
        "BEGIN IONS\n"
        "TITLE=Caffeine MS2 scan\n"
        "SCANS=105\n"
        "RTINSECONDS=241.8\n"
        "PEPMASS=195.0877 84000.5\n"
        "CHARGE=1+\n"
        "ACTIVATION=HCD\n"
        "CE=25.0\n"
        "SMILES=Cn1cnc2c1c(=O)n(C)c(=O)n2C\n"
        "110.0713 18200.0\n"
        "138.0662\t99900.0\n"
        "195.0877 31500.0\n"
        "END IONS\n\n"
        "BEGIN IONS\n"
        "TITLE=Negative mode scan\n"
        "PEPMASS=179.0561\n"
        "CHARGE=1-\n"
        "89.0244 4500.0\n"
        "135.0452 21000.0\n"
        "END IONS\n");
    const auto mgfRes = ms::MgfReader::readBytes(mgfBytes, QStringLiteral("caffeine.mgf"));
    CHECK(mgfRes.ok && mgfRes.experiment.spectra.size() == 2, "MGF multi-scan file parsed");
    if (mgfRes.ok && mgfRes.experiment.spectra.size() == 2) {
        const auto& s0 = mgfRes.experiment.spectra[0];
        const auto& s1 = mgfRes.experiment.spectra[1];
        CHECK(s0.scanNumber == 105 && s0.peaks.size() == 3, "MGF scan 105 and 3 peaks parsed");
        CHECK(s0.polarity == ms::MSPolarity::Positive && s1.polarity == ms::MSPolarity::Negative,
              "MGF 1+ and 1- polarities parsed");
        CHECK(std::abs(s0.precursors[0].selectedIonMz - 195.0877) < 1e-4, "MGF PEPMASS m/z parsed");
    }
    CHECK(!ms::MgfReader::readBytes(QByteArrayLiteral("BEGIN IONS\n100.0 50.0\n")).ok,
          "unclosed BEGIN IONS block is rejected");

    // DTA fixture: MH+ = 1001.5000, z = 2 -> precursor m/z = (1001.5 + 1.007276466621) / 2
    const QByteArray dtaBytes = QByteArrayLiteral(
        "1001.5000 2\n"
        "175.1190 420.5\n"
        "501.2536 1980.0\n"
        "827.3910 760.0\n");
    const auto dtaRes = ms::DtaReader::readBytes(dtaBytes, QStringLiteral("peptide.dta"));
    const double expectedDtaMz = (1001.5000 + ms::DtaReader::kProtonMassDa) / 2.0;
    CHECK(dtaRes.ok && dtaRes.experiment.spectra.size() == 1, "DTA spectrum parsed");
    if (dtaRes.ok) {
        CHECK(std::abs(dtaRes.experiment.spectra[0].precursors[0].selectedIonMz - expectedDtaMz) < 1e-6,
              "DTA precursor m/z computed accurately from MH+ and z=2");
    }
    CHECK(!ms::DtaReader::readBytes(QByteArrayLiteral("1001.5 0\n100.0 50.0\n")).ok,
          "DTA with zero charge is rejected");

    // MSP multi-record fixture (semicolon multi-peak lines + annotated single-peak lines)
    const QByteArray mspBytes = QByteArrayLiteral(
        "Name: Acetaminophen\n"
        "Formula: C8H9NO2\n"
        "InChIKey: RZVAJINKPMORJF-UHFFFAOYSA-N\n"
        "PrecursorMZ: 152.0706\n"
        "Ion_mode: Positive\n"
        "Spectrum_type: MS2\n"
        "Collision_energy: HCD 20 eV\n"
        "Num Peaks: 4\n"
        "65.0386 140; 93.0335 310; 110.0600 999\n"
        "152.0706 420 \"[M+H]+\"\n\n"
        "Name: Salicylic acid\n"
        "Formula: C7H6O3\n"
        "PrecursorMZ: 137.0244\n"
        "Ion_mode: N\n"
        "Spectrum_type: MS2\n"
        "Num Peaks: 4\n"
        "(93.0346,999) \"fragment, (a;b)\", (137.0244,185) 141 12 142 13\n");
    const auto mspRes = ms::MspReader::readBytes(mspBytes, QStringLiteral("library.msp"));
    CHECK(mspRes.ok && mspRes.experiment.spectra.size() == 2, "MSP 2-record library parsed");
    if (mspRes.ok && mspRes.experiment.spectra.size() == 2) {
        CHECK(mspRes.experiment.spectra[0].peaks.size() == 4, "MSP semicolon + quoted-annotation peaks parsed");
        CHECK(mspRes.experiment.spectra[0].peaks[3].annotation == QLatin1String("[M+H]+"),
              "MSP quoted peak annotation preserved on MSPeak");
        CHECK(mspRes.experiment.spectra[1].polarity == ms::MSPolarity::Negative, "MSP negative Ion_mode parsed");

        const auto& mixedPeaks = mspRes.experiment.spectra[1].peaks;
        CHECK(mixedPeaks.size() == 4 && mixedPeaks[0].annotation == QLatin1String("fragment, (a;b)") &&
                  mixedPeaks[1].intensity == 185.0 && mixedPeaks[2].mz == 141.0 && mixedPeaks[3].intensity == 13.0,
              "MSP consumes every parenthesized and space-separated pair and retains the quoted annotation");

        // Export MSP experiment to mzML and verify metadata-loss warnings are reported!
        QByteArray exportedMzml;
        const auto expRes = ms::SpectrumIO::writeMzmlBytes(mspRes.experiment, exportedMzml);
        CHECK(expRes.ok && expRes.metadataLossWarnings.size() >= 2,
              "mzML export of MSP library reports metadata-loss warnings for non-CV fields and inline peak annotations");
    }

    // MSP wrong Num Peaks must fail
    const QByteArray badMsp = QByteArrayLiteral("Name: Broken\nNum Peaks: 3\n100.0 999\n");
    CHECK(!ms::MspReader::readBytes(badMsp).ok, "MSP record with fewer peaks than Num Peaks is rejected");
}

static void test_mgfPrecursorsAndMzmlExport() {
    auto imported = ms::MgfReader::readBytes(QByteArrayLiteral(
        "BEGIN IONS\nSCANS=7\nPEPMASS=500 90 2+\nPEPMASS=600\nCHARGE=2-\n100 10\nEND IONS\n"
        "BEGIN IONS\nSCANS=7\n100 20\nEND IONS\n"
        "BEGIN IONS\n100 30\nEND IONS\n"), QStringLiteral("2025 sample.mgf"));
    CHECK(imported.ok && imported.experiment.spectra.size() == 3, "MGF fixture imports");
    if (!imported.ok || imported.experiment.spectra.size() != 3) return;
    auto& exp = imported.experiment;
    const auto& precursors = exp.spectra[0].precursors;
    CHECK(precursors.size() == 2 && precursors[0].selectedIonMz == 500.0 &&
          precursors[0].hasPeakIntensity && precursors[0].peakIntensity == 90.0 &&
          precursors[0].chargeState == 2 && precursors[1].selectedIonMz == 600.0 &&
          !precursors[1].hasPeakIntensity && precursors[1].chargeState == -2,
          "MGF preserves PEPMASS entries and uses signed CHARGE only where no explicit charge exists");

    exp.spectra[2].id = QStringLiteral("index=0");
    ms::MSPrecursorInfo ref;
    ref.spectrumRef = exp.spectra[2].id;
    exp.spectra[1].precursors.push_back(ref);
    for (bool indexed : {false, true}) {
        ms::MSExportOptions opts;
        opts.indexed = indexed;
        QByteArray bytes;
        const auto written = ms::MzmlWriter::writeBytes(exp, bytes, opts);
        const auto read = ms::MzmlReader::readBytes(bytes);
        CHECK(written.ok && read.ok && read.experiment.spectra.size() == 3, "mzML containing duplicate source IDs round-trips");
        if (!written.ok || !read.ok || read.experiment.spectra.size() != 3) continue;
        const auto& spectra = read.experiment.spectra;
        CHECK(spectra[0].id != spectra[1].id && spectra[0].id != spectra[2].id && spectra[1].id != spectra[2].id &&
                  spectra[2].id == QLatin1String("index=0") && spectra[1].precursors.size() == 1 &&
                  spectra[1].precursors[0].spectrumRef == spectra[2].id,
              "mzML preserves the unique ID and precursor reference while assigning distinct IDs to duplicates");
        CHECK(spectra[0].precursors.size() == 2 && spectra[0].precursors[0].chargeState == 2 &&
                  spectra[0].precursors[1].chargeState == -2,
              "positive and negative precursor charges survive mzML export");
        CHECK(bytes.contains("id=\"2025 sample\"") && bytes.contains("<run id=\"run_1\""),
              "mzML keeps the experiment ID on the root and uses a reserved run ID");

        if (indexed) {
            for (const auto& spec : spectra) {
                const QByteArray offsetTag = "<offset idRef=\"" + spec.id.toUtf8() + "\">";
                const qsizetype tag = bytes.indexOf(offsetTag);
                bool ok = false;
                const qsizetype offset = tag < 0 ? -1 :
                    bytes.mid(tag + offsetTag.size()).split('<').first().toLongLong(&ok);
                CHECK(ok && offset >= 0 && bytes.mid(offset).startsWith("<spectrum index=") &&
                          bytes.mid(offset, bytes.indexOf('>', offset) - offset).contains("id=\"" + spec.id.toUtf8() + "\""),
                      "indexed mzML offset points to a spectrum with the matching final ID");
            }
        }

        QByteArray multiIon = bytes;
        multiIon.replace("</selectedIonList>", "<selectedIon><cvParam accession=\"MS:1000744\" value=\"700\"/>"
                                                "</selectedIon></selectedIonList>");
        const auto rejected = ms::MzmlReader::readBytes(multiIon);
        CHECK(!rejected.ok && rejected.error.contains(QLatin1String("Multiple selected ions")),
              "mzML rejects a second selected ion instead of combining its fields with the first");

        QTemporaryDir dir;
        const QString path = dir.filePath(QStringLiteral("existing.mzML"));
        QFile existing(path);
        const bool saved = existing.open(QIODevice::WriteOnly) && existing.write("original") == 8;
        existing.close();
        auto invalidXml = exp;
        invalidXml.spectra[0].title = QString(QChar(1));
        const auto badBytes = ms::MzmlWriter::writeBytes(invalidXml, bytes, opts);
        const auto badFile = ms::MzmlWriter::writeFile(invalidXml, path, opts);
        CHECK(!badBytes.ok && bytes.isEmpty() && !badFile.ok && saved &&
                  existing.open(QIODevice::ReadOnly) && existing.readAll() == "original",
              "XML serialization failure returns no bytes and preserves an existing target file");
    }
    for (const QString& unresolvedRef : {QStringLiteral("scan=7"), QStringLiteral("scan=99")}) {
        exp.spectra[1].precursors[0].spectrumRef = unresolvedRef;
        QByteArray bytes;
        const auto result = ms::MzmlWriter::writeBytes(exp, bytes);
        CHECK(result.ok && !bytes.isEmpty() && !bytes.contains("spectrumRef=") &&
                  anyContainsWarning(result.metadataLossWarnings, unresolvedRef),
              "ambiguous and missing precursor references are omitted with a loss warning instead of failing export");
    }
}

static void test_msFacadeAsyncAndPeakModel() {
    std::printf("--- Test 4: MSFacade async worker import/export & MSPeakListModel ---\n");
    QTemporaryDir dir;
    const QString mgfPath = dir.filePath(QStringLiteral("async_test.mgf"));
    {
        QFile f(mgfPath);
        if (f.open(QIODevice::WriteOnly)) {
            f.write("BEGIN IONS\nTITLE=Async Scan\nPEPMASS=250.12\nCHARGE=1+\n"
                    "100.05 100.0\n150.08 1000.0\n200.11 40.0\nEND IONS\n");
            f.close();
        }
    }

    MSFacade facade;
    QEventLoop loop;
    bool finishedOk = false;
    QObject::connect(&facade, &MSFacade::importFinished, &loop, [&](bool ok, const QString&) {
        finishedOk = ok;
        loop.quit();
    });
    QTimer::singleShot(5000, &loop, &QEventLoop::quit);

    facade.importFromUrl(QUrl::fromLocalFile(mgfPath));
    loop.exec();

    CHECK(finishedOk && facade.hasExperiment(), "MSFacade async importFromUrl succeeds");
    CHECK(facade.peakModel()->totalPeakCount() == 3, "MSPeakListModel exposes 3 peaks");
    facade.setPeakFilter(5.0, true, QString()); // >= 5% removes 40/1000 (4%), sorts 1000 then 100
    CHECK(facade.peakModel()->filteredPeakCount() == 2, "MSPeakListModel >=5% filter retains 2 peaks");
    CHECK(std::abs(facade.peakModel()->peakAtRow(0).value(QStringLiteral("mz")).toDouble() - 150.08) < 1e-6,
          "MSPeakListModel descending intensity sort places base peak first");

    // Exclusive SpectrumPlotItem ownership across document switches
    SpectrumPlotItem sharedPlot;
    MSFacade secondFacade;
    facade.attachPlotItem(&sharedPlot);
    CHECK(sharedPlot.attachedFacade() == &facade && sharedPlot.pointCount() == 3,
          "shared SpectrumPlotItem attaches to first MSFacade");

    secondFacade.attachPlotItem(&sharedPlot);
    CHECK(sharedPlot.attachedFacade() == &secondFacade && sharedPlot.pointCount() == 0,
          "attaching second MSFacade detaches first facade and resets plot to second facade");

    // Updating detached first facade must not overwrite shared plot or feed peak selection across facades
    facade.clearExperiment();
    ms::MSExperiment altExp;
    altExp.id = QStringLiteral("alt");
    altExp.sourceFormat = QStringLiteral("MGF");
    ms::MSSpectrum altSpec;
    altSpec.id = QStringLiteral("scan=1");
    altSpec.peaks = {{1, 300.10, 500.0}, {2, 400.20, 900.0}};
    altExp.spectra.push_back(altSpec);
    facade.setExperimentDirect(altExp);
    CHECK(sharedPlot.pointCount() == 0,
          "detached first MSFacade update does not overwrite shared SpectrumPlotItem");

    sharedPlot.setSelectedPeakId(2);
    CHECK(facade.selectedPeakId() == -1 && secondFacade.selectedPeakId() == 2,
          "shared SpectrumPlotItem selection signal routes only to currently attached MSFacade");

    // Export cancellation aborts before committing file to disk
    const QString cancelledPath = dir.filePath(QStringLiteral("cancelled_out.mzML"));
    std::atomic<bool> cancelNow{true};
    const ms::MSExportResult cancelRes = ms::SpectrumIO::writeMzmlFile(altExp, cancelledPath, {}, &cancelNow);
    CHECK(!cancelRes.ok && !QFile::exists(cancelledPath),
          "cancelled writeMzmlFile aborts without committing target file");
}

static void test_postMergeSweepRegressions() {
    std::printf("--- Test 5: Post-merge MS sweep regressions ---\n");
    // 1. 0-peak spectrum with zlibCompress = true round-trips cleanly
    {
        ms::MSExperiment emptyPeakExp;
        emptyPeakExp.id = QStringLiteral("zero_peaks");
        ms::MSSpectrum s;
        s.index = 0;
        s.id = QStringLiteral("scan=1");
        s.msLevel = 1;
        emptyPeakExp.spectra.push_back(s);

        ms::MSExportOptions opts;
        opts.zlibCompress = true;
        QByteArray outBytes;
        const auto wRes = ms::MzmlWriter::writeBytes(emptyPeakExp, outBytes, opts);
        const auto rRes = ms::MzmlReader::readBytes(outBytes);
        CHECK(wRes.ok && rRes.ok && rRes.experiment.spectra.size() == 1 &&
                  rRes.experiment.spectra[0].peaks.empty(),
              "0-peak spectrum with zlibCompress=true emits valid RFC 1950 stream and round-trips");
    }

    // 2. Trailing garbage after zlib stream is rejected
    {
        const std::vector<double> vals = {100.0, 200.0};
        const QByteArray cleanB64 = ms::MzmlBinaryCodec::encodeBase64Floats(vals, true, true);
        QByteArray rawZlib = QByteArray::fromBase64(cleanB64);
        rawZlib.append("GARBAGE", 7);
        std::vector<double> decoded;
        QString err;
        const bool ok = ms::MzmlBinaryCodec::decodeBase64Floats(
            QString::fromLatin1(rawZlib.toBase64()),
            2,
            ms::MzmlFloatPrecision::Float64,
            ms::MzmlCompressionMode::Zlib,
            decoded,
            err);
        CHECK(!ok && !err.isEmpty(), "zlib payload with trailing garbage bytes is rejected");
    }

    // 3. 32-bit integer supplementary charge array (MS:1000516 + MS:1000519) is accepted
    {
        const std::vector<double> mzs = {150.1, 300.2};
        const std::vector<double> ints = {500.0, 1000.0};
        const qint32 charges[2] = {1, 2};
        const QByteArray chargeRaw(reinterpret_cast<const char*>(charges), sizeof(charges));
        const QByteArray xml = QByteArrayLiteral(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
            "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n"
            "  <run id=\"r1\">\n"
            "    <spectrumList count=\"1\">\n"
            "      <spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"2\">\n"
            "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/>\n"
            "        <binaryDataArrayList count=\"3\">\n"
            "          <binaryDataArray>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\"/>\n"
            "            <binary>") + makeRawFloatBytes(mzs, true, false) + QByteArrayLiteral("</binary>\n"
            "          </binaryDataArray>\n"
            "          <binaryDataArray>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>\n"
            "            <binary>") + makeRawFloatBytes(ints, true, false) + QByteArrayLiteral("</binary>\n"
            "          </binaryDataArray>\n"
            "          <binaryDataArray>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000519\" name=\"32-bit integer\"/>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>\n"
            "            <cvParam cvRef=\"MS\" accession=\"MS:1000516\" name=\"charge array\"/>\n"
            "            <binary>") + chargeRaw.toBase64() + QByteArrayLiteral("</binary>\n"
            "          </binaryDataArray>\n"
            "        </binaryDataArrayList>\n"
            "      </spectrum>\n"
            "    </spectrumList>\n"
            "  </run>\n"
            "</mzML>\n");
        const auto res = ms::MzmlReader::readBytes(xml);
        CHECK(res.ok && res.experiment.spectra.size() == 1 && res.experiment.spectra[0].peaks.size() == 2,
              "supplementary 32-bit integer charge array is accepted without failing spectrum import");
    }

    // 4. Unresolved precursor spectrumRef does not falsely match auto-generated scan=1 ID
    {
        ms::MSExperiment exp;
        ms::MSSpectrum s0;
        s0.index = 0;
        s0.id.clear(); // auto-assigned scan=1, not a real source ID
        s0.msLevel = 1;
        s0.peaks = {{0, 200.0, 100.0, {}}};
        ms::MSSpectrum s1;
        s1.index = 1;
        s1.id = QStringLiteral("scan=2");
        s1.msLevel = 2;
        ms::MSPrecursorInfo prec;
        prec.selectedIonMz = 200.0;
        prec.spectrumRef = QStringLiteral("scan=1");
        s1.precursors.push_back(prec);
        s1.peaks = {{0, 100.0, 50.0, {}}};
        exp.spectra = {s0, s1};

        QByteArray bytes;
        const auto wRes = ms::MzmlWriter::writeBytes(exp, bytes);
        CHECK(wRes.ok && !bytes.contains("spectrumRef=") &&
                  anyContainsWarning(wRes.metadataLossWarnings, QStringLiteral("scan=1")),
              "precursor spectrumRef='scan=1' is omitted with a warning when source spectrum[0].id was empty");
    }

    // 5. MSFacade::attachPlotItem preserves selectedPeakId across shared plot switches
    {
        ms::MSExperiment exp;
        ms::MSSpectrum spec;
        spec.id = QStringLiteral("scan=1");
        spec.peaks = {{10, 100.0, 500.0, {}}, {20, 200.0, 1000.0, {}}};
        exp.spectra.push_back(spec);

        MSFacade f1;
        MSFacade f2;
        f1.setExperimentDirect(exp);
        f1.setSelectedPeakId(20);
        CHECK(f1.selectedPeakId() == 20, "f1 selectedPeakId set to 20");

        SpectrumPlotItem plot;
        f2.attachPlotItem(&plot);
        f1.attachPlotItem(&plot);
        CHECK(f1.selectedPeakId() == 20 && plot.selectedPeakId() == 20,
              "re-attaching shared SpectrumPlotItem preserves MSFacade selectedPeakId");
    }

    // 6. SpectrumPlotItem handles extreme 1e300 intensities without hanging or UB
    {
        ms::MSSpectrum hugeSpec;
        hugeSpec.id = QStringLiteral("huge");
        hugeSpec.peaks = {{0, 100.0, 1e300, {}}, {1, 500.0, 5e299, {}}};
        SpectrumPlotItem plot;
        plot.setWidth(400);
        plot.setHeight(240);
        plot.setSpectrum(std::make_shared<ms::MSSpectrum>(hugeSpec));
        QImage canvas(400, 240, QImage::Format_ARGB32);
        QPainter painter(&canvas);
        plot.paint(&painter);
        painter.end();
        CHECK(plot.pointCount() == 2 && std::isfinite(plot.viewMinMz()) && std::isfinite(plot.viewMaxMz()),
              "SpectrumPlotItem clamps extreme 1e300 intensities and paints cleanly");
    }

    // 7. Float32 boundary 1e39 promotes to 64-bit, negative intensity is rejected,
    // scientific-notation m/z filter works, and detectFormat handles mixed-case headers
    {
        ms::MSExperiment bigExp;
        bigExp.id = QStringLiteral("big_peak");
        ms::MSSpectrum s;
        s.index = 0;
        s.id = QStringLiteral("scan=1");
        s.msLevel = 1;
        s.peaks.push_back({0, 100.0, 1e39, {}});
        bigExp.spectra.push_back(s);

        ms::MSExportOptions opts;
        opts.use64BitMz = false;
        opts.use64BitIntensity = false;
        opts.zlibCompress = false;
        QByteArray outBytes;
        const auto wRes = ms::MzmlWriter::writeBytes(bigExp, outBytes, opts);
        const auto rRes = ms::MzmlReader::readBytes(outBytes);
        CHECK(wRes.ok && rRes.ok && rRes.experiment.spectra.size() == 1 &&
                  rRes.experiment.spectra[0].peaks.size() == 1 &&
                  rRes.experiment.spectra[0].peaks[0].intensity == 1e39,
              "intensity 1e39 is promoted to 64-bit instead of overflowing float32 to inf");

        const double firstAboveFloatMax = std::nextafter(
            static_cast<double>(std::numeric_limits<float>::max()),
            std::numeric_limits<double>::infinity());
        ms::MSExperiment boundaryExp;
        boundaryExp.id = QStringLiteral("float_boundary_peak");
        ms::MSSpectrum bs;
        bs.index = 0;
        bs.id = QStringLiteral("scan=1");
        bs.msLevel = 1;
        bs.peaks.push_back({0, 100.0, firstAboveFloatMax, {}});
        boundaryExp.spectra.push_back(bs);
        QByteArray bOutBytes;
        const auto bwRes = ms::MzmlWriter::writeBytes(boundaryExp, bOutBytes, opts);
        const auto brRes = ms::MzmlReader::readBytes(bOutBytes);
        CHECK(bwRes.ok && brRes.ok && brRes.experiment.spectra.size() == 1 &&
                  brRes.experiment.spectra[0].peaks.size() == 1 &&
                  brRes.experiment.spectra[0].peaks[0].intensity == firstAboveFloatMax,
              "first double above float32 max is promoted to 64-bit and round-trips exactly");

        ms::MSExperiment negExp = bigExp;
        negExp.spectra[0].peaks[0].intensity = -5.0;
        QByteArray negBytes;
        CHECK(!ms::MzmlWriter::writeBytes(negExp, negBytes).ok,
              "MzmlWriter rejects negative peak intensities");

        ms::MSExperiment sciExp;
        ms::MSSpectrum sciSpec;
        sciSpec.id = QStringLiteral("scan=1");
        sciSpec.peaks = {{1, 0.015, 100.0, {}}, {2, 250.0, 500.0, {}}};
        sciExp.spectra.push_back(sciSpec);
        MSFacade sciFacade;
        sciFacade.setExperimentDirect(sciExp);
        sciFacade.setPeakFilter(0.0, false, QStringLiteral("1.5e-2"));
        CHECK(sciFacade.peakModel()->rowCount() == 1,
              "MSFacade peak search matches scientific-notation m/z queries ('1.5e-2')");

        CHECK(ms::SpectrumIO::detectFormat(QString(), QByteArrayLiteral("begin ions\n100 50\nend ions\n")) == QStringLiteral("MGF"),
              "SpectrumIO::detectFormat recognizes lowercase 'begin ions' MGF header");

        // Round-2 MS regressions: UTF-8 BOM on MGF/DTA/MSP, Mascot '/' comment inside BEGIN IONS,
        // and single-sided isolation window offset round-trip
        const QByteArray bomMgf = QByteArrayLiteral("\xEF\xBB\xBF" "BEGIN IONS\nTITLE=bom_scan\n/ Mascot comment inside block\n120.5 900\nEND IONS\n");
        CHECK(ms::SpectrumIO::detectFormat(QString(), bomMgf) == QStringLiteral("MGF"),
              "detectFormat strips UTF-8 BOM before sniffing MGF");
        const auto bomMgfRes = ms::MgfReader::readBytes(bomMgf);
        CHECK(bomMgfRes.ok && bomMgfRes.experiment.spectra.size() == 1 &&
                  bomMgfRes.experiment.spectra[0].peaks.size() == 1,
              "MgfReader strips UTF-8 BOM and ignores Mascot '/' comments inside BEGIN IONS");

        const QByteArray bomDta = QByteArrayLiteral("\xEF\xBB\xBF" "500.25 2\n150.1 400\n");
        CHECK(ms::SpectrumIO::detectFormat(QString(), bomDta) == QStringLiteral("DTA") &&
                  ms::DtaReader::readBytes(bomDta).ok,
              "detectFormat and DtaReader handle UTF-8 BOM on DTA line 1");

        const QByteArray bomMsp = QByteArrayLiteral("\xEF\xBB\xBF" "Name: Test\nNUM_PEAKS: 1\n100.0 250.0\n");
        CHECK(ms::SpectrumIO::detectFormat(QString(), bomMsp) == QStringLiteral("MSP") &&
                  ms::MspReader::readBytes(bomMsp).ok,
              "detectFormat (NUM_PEAKS:) and MspReader handle UTF-8 BOM on MSP line 1");

        ms::MSExperiment isoExp;
        isoExp.id = QStringLiteral("iso_single_offset");
        ms::MSSpectrum isoSpec;
        isoSpec.index = 0;
        isoSpec.id = QStringLiteral("scan=1");
        isoSpec.msLevel = 2;
        ms::MSPrecursorInfo prec;
        prec.hasIsolationTargetMz = true;
        prec.isolationTargetMz = 400.0;
        prec.hasIsolationOffsets = true;
        prec.hasIsolationLowerOffset = true;
        prec.isolationLowerOffset = 1.25;
        prec.hasSelectedIonMz = true;
        prec.selectedIonMz = 400.0;
        isoSpec.precursors.push_back(prec);
        isoSpec.peaks.push_back({0, 200.0, 50.0, {}});
        isoExp.spectra.push_back(isoSpec);
        QByteArray isoXml;
        const auto isoW = ms::MzmlWriter::writeBytes(isoExp, isoXml);
        const auto isoR = ms::MzmlReader::readBytes(isoXml);
        CHECK(isoW.ok && isoR.ok && isoR.experiment.spectra.size() == 1 &&
                  isoR.experiment.spectra[0].precursors.size() == 1 &&
                  isoR.experiment.spectra[0].precursors[0].hasIsolationLowerOffset &&
                  !isoR.experiment.spectra[0].precursors[0].hasIsolationUpperOffset,
              "single isolation window offset round-trips through mzML without fabricating a 0.0 sibling offset");

        // Round-3 MS regressions: invalid m/z filter returns 0 rows, MS:1000786 value attribute + scanList param isolation,
        // and oversized Base64 rejection before decode
        sciFacade.setPeakFilter(0.0, false, QStringLiteral("not_a_number"));
        CHECK(sciFacade.peakModel()->rowCount() == 2,
              "invalid non-numeric m/z filter applies no filter (all peaks shown)");
        for (const QString& bad : {QStringLiteral("abc"), QStringLiteral("100-")}) {
            sciFacade.setPeakFilter(0.0, false, bad);
            CHECK(sciFacade.peakModel()->rowCount() == 2, "invalid m/z filter text applies no filter");
        }
        sciFacade.setPeakFilter(0.0, false, QStringLiteral("0,015"));
        CHECK(sciFacade.peakModel()->rowCount() == 1, "comma decimal separator is accepted in the m/z filter");
        sciFacade.setPeakFilter(0.0, false, QStringLiteral("0.01-0.02"));
        CHECK(sciFacade.peakModel()->rowCount() == 1, "valid m/z range filter still filters");

        const QString oversizedB64(static_cast<qsizetype>(ms::MzmlBinaryCodec::kMaxPointsPerSpectrum * 6), QLatin1Char('A'));
        std::vector<double> dummyOut;
        QString b64Err;
        CHECK(!ms::MzmlBinaryCodec::decodeBase64Floats(
                  oversizedB64, -1, ms::MzmlFloatPrecision::Float32, ms::MzmlCompressionMode::None, dummyOut, b64Err),
              "MzmlBinaryCodec rejects oversized Base64 payload before decoding");

        const QByteArray suppMzml = QByteArrayLiteral(
            "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
            "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n"
            "  <run id=\"r1\">\n"
            "    <spectrumList count=\"1\">\n"
            "      <spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"1\">\n"
            "        <cvParam accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/>\n"
            "        <cvParam accession=\"MS:1000127\" name=\"centroid spectrum\" value=\"\"/>\n"
            "        <scanList count=\"1\">\n"
            "          <cvParam accession=\"MS:1000795\" name=\"no combination\" value=\"\"/>\n"
            "          <userParam name=\"wrapper_only_leak\" value=\"1\"/>\n"
            "          <scan/>\n"
            "        </scanList>\n"
            "        <binaryDataArrayList count=\"3\">\n"
            "          <binaryDataArray>\n"
            "            <cvParam accession=\"MS:1000514\" name=\"m/z array\" value=\"\"/>\n"
            "            <cvParam accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/>\n"
            "            <cvParam accession=\"MS:1000576\" name=\"no compression\" value=\"\"/>\n"
            "            <binary>AAAAAAAAWUA=</binary>\n"
            "          </binaryDataArray>\n"
            "          <binaryDataArray>\n"
            "            <cvParam accession=\"MS:1000515\" name=\"intensity array\" value=\"\"/>\n"
            "            <cvParam accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/>\n"
            "            <cvParam accession=\"MS:1000576\" name=\"no compression\" value=\"\"/>\n"
            "            <binary>AAAAAAAA8D8=</binary>\n"
            "          </binaryDataArray>\n"
            "          <binaryDataArray>\n"
            "            <cvParam accession=\"MS:1000786\" name=\"non-standard data array\" value=\"ion_mobility\"/>\n"
            "            <cvParam accession=\"MS:1000523\" name=\"64-bit float\" value=\"\"/>\n"
            "            <cvParam accession=\"MS:1000576\" name=\"no compression\" value=\"\"/>\n"
            "            <binary>AAAAAAAACEA=</binary>\n"
            "          </binaryDataArray>\n"
            "        </binaryDataArrayList>\n"
            "      </spectrum>\n"
            "    </spectrumList>\n"
            "  </run>\n"
            "</mzML>\n");
        const auto suppRes = ms::MzmlReader::readBytes(suppMzml);
        CHECK(suppRes.ok && suppRes.experiment.spectra.size() == 1 &&
                  !suppRes.experiment.spectra[0].extraMetadata.contains(QStringLiteral("wrapper_only_leak")) &&
                  suppRes.experiment.spectra[0].extraMetadata.contains(
                      QStringLiteral("supplementary_array:non-standard data array (ion_mobility)")),
              "MzmlReader isolates scanList wrapper params and names MS:1000786 array from cvParam value");
    }
}

static ms::MSExperiment makeTwoSpectrumExperiment() {
    ms::MSExperiment exp;
    exp.id = QStringLiteral("fidelity");
    for (int i = 0; i < 2; ++i) {
        ms::MSSpectrum sp;
        sp.index = i;
        sp.id = QStringLiteral("scan=%1").arg(i + 1);
        sp.msLevel = 1;
        sp.peaks = {{1, 100.0 + i, 10.0, {}}, {2, 200.0 + i, 20.0, {}}};
        exp.spectra.push_back(sp);
    }
    return exp;
}

static bool anyContains(const QStringList& list, const QString& needle) {
    for (const QString& s : list) {
        if (s.contains(needle)) return true;
    }
    return false;
}

static void test_mzmlImportWarnings() {
    std::printf("--- Test 6: mzML import warnings (chromatograms, unmapped cvParams, supplementary arrays) ---\n");
    const std::vector<double> mzs = {150.1, 300.2};
    const std::vector<double> ints = {500.0, 1000.0};
    const qint32 charges[2] = {1, 2};
    const QByteArray chargeRaw(reinterpret_cast<const char*>(charges), sizeof(charges));
    const QByteArray xml = QByteArrayLiteral(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
        "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\" version=\"1.1.0\">\n"
        "  <run id=\"r1\">\n"
        "    <spectrumList count=\"1\">\n"
        "      <spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"2\">\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000511\" name=\"ms level\" value=\"1\"/>\n"
        "        <cvParam cvRef=\"MS\" accession=\"MS:1000927\" name=\"ion injection time\" value=\"5\"/>\n"
        "        <scanList count=\"1\"><scan>\n"
        "          <cvParam cvRef=\"MS\" accession=\"MS:1000512\" name=\"filter string\" value=\"FTMS\"/>\n"
        "        </scan></scanList>\n"
        "        <binaryDataArrayList count=\"3\">\n"
        "          <binaryDataArray>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000514\" name=\"m/z array\"/>\n"
        "            <binary>") + makeRawFloatBytes(mzs, true, false) + QByteArrayLiteral("</binary>\n"
        "          </binaryDataArray>\n"
        "          <binaryDataArray>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000523\" name=\"64-bit float\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000515\" name=\"intensity array\"/>\n"
        "            <binary>") + makeRawFloatBytes(ints, true, false) + QByteArrayLiteral("</binary>\n"
        "          </binaryDataArray>\n"
        "          <binaryDataArray>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000519\" name=\"32-bit integer\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000576\" name=\"no compression\"/>\n"
        "            <cvParam cvRef=\"MS\" accession=\"MS:1000516\" name=\"charge array\"/>\n"
        "            <binary>") + chargeRaw.toBase64() + QByteArrayLiteral("</binary>\n"
        "          </binaryDataArray>\n"
        "        </binaryDataArrayList>\n"
        "      </spectrum>\n"
        "    </spectrumList>\n"
        "    <chromatogramList count=\"2\">\n"
        "      <chromatogram index=\"0\" id=\"TIC\" defaultArrayLength=\"0\"/>\n"
        "      <chromatogram index=\"1\" id=\"BPC\" defaultArrayLength=\"0\"/>\n"
        "    </chromatogramList>\n"
        "  </run>\n"
        "</mzML>\n");
    const auto res = ms::MzmlReader::readBytes(xml, QStringLiteral("warn.mzML"));
    CHECK(res.ok && res.experiment.spectra.size() == 1 && res.experiment.spectra[0].peaks.size() == 2,
          "mzML with chromatogramList and unmapped cvParams still imports its spectrum");
    CHECK(res.warnings.size() == 3, "mzML import reports exactly three aggregated warnings for this file");
    CHECK(anyContains(res.warnings, QStringLiteral("chromatogramList")) &&
              anyContains(res.warnings, QStringLiteral("2 chromatogram")),
          "skipped chromatogramList is reported with its chromatogram count");
    CHECK(anyContains(res.warnings, QStringLiteral("MS:1000927")) && anyContains(res.warnings, QStringLiteral("MS:1000512")) &&
              anyContains(res.warnings, QStringLiteral("2 cvParam")),
          "unmapped spectrum and scan cvParams are counted and named in one warning");
    CHECK(anyContains(res.warnings, QStringLiteral("charge array")) &&
              anyContains(res.warnings, QStringLiteral("values are not retained")),
          "supplementary array values not kept is reported once");

    // A file written by this app imports without warnings.
    QByteArray bytes;
    const auto wr = ms::MzmlWriter::writeBytes(makeTwoSpectrumExperiment(), bytes);
    const auto rr = ms::MzmlReader::readBytes(bytes);
    CHECK(wr.ok && rr.ok && rr.warnings.isEmpty(), "mzML written by MzmlWriter re-imports with no warnings");
}

static void test_collisionEnergyUnits() {
    std::printf("--- Test 7: collision-energy units are never invented ---\n");
    const auto msp = ms::MspReader::readBytes(QByteArrayLiteral(
        "Name: a\nPrecursorMZ: 100\nCollision_energy: 20 eV\nNum Peaks: 1\n50 10\n\n"
        "Name: b\nPrecursorMZ: 100\nCollision_energy: 30 NCE\nNum Peaks: 1\n50 10\n\n"
        "Name: c\nPrecursorMZ: 100\nCollision_energy: 35%\nNum Peaks: 1\n50 10\n\n"
        "Name: d\nPrecursorMZ: 100\nCollision_energy: 25\nNum Peaks: 1\n50 10\n\n"
        "Name: e\nPrecursorMZ: 100\nCollision_energy: 20 eV (NCE 30)\nNum Peaks: 1\n50 10\n"));
    CHECK(msp.ok && msp.experiment.spectra.size() == 5, "MSP collision-energy fixture parses");
    if (msp.ok && msp.experiment.spectra.size() == 5) {
        const auto& sp = msp.experiment.spectra;
        CHECK(sp[0].precursors[0].collisionEnergyUnit == QLatin1String("eV"), "MSP '20 eV' gives eV");
        CHECK(sp[1].precursors[0].collisionEnergyUnit == QLatin1String("%"), "MSP '30 NCE' gives %");
        CHECK(sp[2].precursors[0].collisionEnergyUnit == QLatin1String("%"), "MSP '35%' gives %");
        CHECK(sp[3].precursors[0].hasCollisionEnergy && sp[3].precursors[0].collisionEnergyUnit.isEmpty(),
              "MSP unit-less collision energy keeps an empty unit");
        CHECK(sp[4].precursors[0].hasCollisionEnergy &&
                  std::abs(sp[4].precursors[0].collisionEnergy - 20.0) < 1e-9 &&
                  sp[4].precursors[0].collisionEnergyUnit == QLatin1String("eV"),
              "MSP '20 eV (NCE 30)' pairs 20 with eV, not later NCE");
    }

    const auto mgf = ms::MgfReader::readBytes(QByteArrayLiteral(
        "BEGIN IONS\nPEPMASS=100\nCE=25\n50 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=100\nCE=20 eV\n50 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=100\nCE=30 NCE\n50 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=100\nCE=20-40 eV\n50 10\nEND IONS\n"));
    CHECK(mgf.ok && mgf.experiment.spectra.size() == 4, "MGF collision-energy fixture parses");
    if (mgf.ok && mgf.experiment.spectra.size() == 4) {
        const auto& sp = mgf.experiment.spectra;
        CHECK(sp[0].precursors[0].hasCollisionEnergy && sp[0].precursors[0].collisionEnergyUnit.isEmpty(),
              "MGF unit-less CE keeps an empty unit");
        CHECK(sp[1].precursors[0].collisionEnergyUnit == QLatin1String("eV"), "MGF '20 eV' gives eV");
        CHECK(sp[2].precursors[0].collisionEnergyUnit == QLatin1String("%"), "MGF '30 NCE' gives %");
        CHECK(!sp[3].precursors[0].hasCollisionEnergy &&
                  sp[3].extraMetadata.value(QStringLiteral("CE")) == QLatin1String("20-40 eV"),
              "MGF '20-40 eV' range is preserved in extraMetadata, not truncated to 20 eV");
    }

    // Writer and reader round trip for eV, %, and unknown unit
    ms::MSExperiment exp;
    exp.id = QStringLiteral("ce");
    const QString units[3] = {QStringLiteral("eV"), QStringLiteral("%"), QString()};
    for (int i = 0; i < 3; ++i) {
        ms::MSSpectrum sp;
        sp.index = i;
        sp.id = QStringLiteral("scan=%1").arg(i + 1);
        sp.msLevel = 2;
        sp.peaks = {{1, 100.0, 10.0, {}}};
        ms::MSPrecursorInfo pr;
        pr.hasSelectedIonMz = true;
        pr.selectedIonMz = 200.0;
        pr.hasCollisionEnergy = true;
        pr.collisionEnergy = 20.0 + i;
        pr.collisionEnergyUnit = units[i];
        sp.precursors.push_back(pr);
        exp.spectra.push_back(sp);
    }
    QByteArray bytes;
    const auto wr = ms::MzmlWriter::writeBytes(exp, bytes);
    const auto rr = ms::MzmlReader::readBytes(bytes);
    CHECK(wr.ok && rr.ok && rr.experiment.spectra.size() == 3, "collision-energy experiment round-trips through mzML");
    CHECK(bytes.count("accession=\"MS:1000045\"") == 1 && bytes.count("accession=\"MS:1000138\"") == 1 &&
              bytes.contains("name=\"collision energy\" value=\"22\"/>") &&
              !bytes.contains("accession=\"MS:1000045\" name=\"collision energy\" value=\"22\""),
          "eV uses MS:1000045, % uses MS:1000138, unknown unit is a unit-less userParam");
    CHECK(bytes.contains("accession=\"MS:1000138\" name=\"normalized collision energy\" value=\"21\" unitCvRef=\"UO\" unitAccession=\"UO:0000187\""),
          "% collision energy is written as MS:1000138 with the UO percent unit");
    CHECK(anyContains(wr.metadataLossWarnings, QStringLiteral("unit was not stated")),
          "export warns that a collision-energy unit was not stated");
    if (rr.ok && rr.experiment.spectra.size() == 3) {
        const auto& sp = rr.experiment.spectra;
        CHECK(sp[0].precursors[0].collisionEnergyUnit == QLatin1String("eV") &&
                  sp[1].precursors[0].collisionEnergyUnit == QLatin1String("%") &&
                  sp[2].precursors[0].hasCollisionEnergy && sp[2].precursors[0].collisionEnergyUnit.isEmpty() &&
                  std::abs(sp[2].precursors[0].collisionEnergy - 22.0) < 1e-9,
              "eV, % and unknown units survive the mzML round trip");
    }
}

static void test_mgfUnsignedChargePolarity() {
    std::printf("--- Test 8: unsigned MGF CHARGE leaves polarity Unknown ---\n");
    const auto res = ms::MgfReader::readBytes(QByteArrayLiteral(
        "BEGIN IONS\nPEPMASS=500\nCHARGE=2\n100 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=500 90 3\n100 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=500\nCHARGE=2+ and 3+\n100 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=500\nCHARGE=2-\n100 10\nEND IONS\n"));
    CHECK(res.ok && res.experiment.spectra.size() == 4, "MGF charge fixture parses");
    if (!res.ok || res.experiment.spectra.size() != 4) return;
    const auto& sp = res.experiment.spectra;
    CHECK(sp[0].polarity == ms::MSPolarity::Unknown && sp[0].precursors[0].chargeState == 2,
          "unsigned CHARGE keeps the charge and leaves polarity Unknown");
    CHECK(sp[1].polarity == ms::MSPolarity::Unknown && sp[1].precursors[0].chargeState == 3,
          "unsigned PEPMASS charge leaves polarity Unknown");
    CHECK(sp[2].polarity == ms::MSPolarity::Positive && sp[2].precursors[0].chargeState == 2,
          "signed multi-charge value keeps the first charge and its sign");
    CHECK(sp[3].polarity == ms::MSPolarity::Negative && sp[3].precursors[0].chargeState == -2,
          "signed negative CHARGE still sets Negative polarity");
    CHECK(res.warnings.size() == 1 && res.warnings[0].contains(QStringLiteral("1 CHARGE")),
          "multi-charge cut to the first charge is reported once");

    QByteArray bytes;
    ms::MSExperiment unsignedOnly;
    unsignedOnly.spectra.push_back(sp[0]);
    const auto wr = ms::MzmlWriter::writeBytes(unsignedOnly, bytes);
    CHECK(wr.ok && !bytes.contains("MS:1000130") && !bytes.contains("MS:1000129"),
          "export of Unknown polarity writes no polarity CV term");
}

static void test_mspChargeParsing() {
    std::printf("--- Test 9: MSP Charge and Precursor_type set the precursor charge ---\n");
    auto record = [](const QByteArray& headers) {
        return QByteArrayLiteral("Name: r\n") + headers + QByteArrayLiteral("Num Peaks: 1\n50 10\n\n");
    };
    const QByteArray data =
        record("Charge: 2\n") +                                    // 0
        record("Charge: 2+\n") +                                   // 1
        record("Charge: -1\n") +                                   // 2
        record("Precursor_type: [M+H]+\n") +                       // 3
        record("Precursor_type: [M+2H]2+\n") +                     // 4
        record("Precursor_type: [M-H]-\n") +                       // 5
        record("Precursor_type: [M+Na]+\n") +                      // 6
        record("Precursor_type: [M+2H]+\n") +                      // 7 ambiguous
        record("Charge: abc\nPrecursor_type: M+H\n") +             // 8 unparseable
        record("PrecursorMZ: 300\nCharge: 3\nPrecursor_type: [M+H]+\n"); // 9 Charge wins
    const auto res = ms::MspReader::readBytes(data);
    CHECK(res.ok && res.experiment.spectra.size() == 10, "MSP charge fixture parses");
    if (!res.ok || res.experiment.spectra.size() != 10) return;
    const auto& sp = res.experiment.spectra;
    auto chargeOf = [&](size_t i, int expected) {
        return sp[i].precursors.size() == 1 && sp[i].precursors[0].hasChargeState &&
               sp[i].precursors[0].chargeState == expected && !sp[i].precursors[0].hasSelectedIonMz;
    };
    CHECK(chargeOf(0, 2) && chargeOf(1, 2) && chargeOf(2, -1), "MSP Charge: 2, 2+ and -1 parsed without an invented m/z");
    CHECK(chargeOf(3, 1) && chargeOf(4, 2) && chargeOf(5, -1) && chargeOf(6, 1),
          "MSP Precursor_type [M+H]+, [M+2H]2+, [M-H]-, [M+Na]+ give the adduct charge");
    CHECK(sp[7].precursors.empty() && sp[8].precursors.empty(),
          "ambiguous or unparseable charge text is skipped");
    CHECK(sp[9].precursors.size() == 1 && sp[9].precursors[0].chargeState == 3 &&
              sp[9].precursors[0].selectedIonMz == 300.0,
          "explicit Charge wins over the Precursor_type adduct");
    CHECK(sp[4].extraMetadata.value(QStringLiteral("Precursor_type")) == QLatin1String("[M+2H]2+"),
          "original Precursor_type text stays in extraMetadata");
    QByteArray bytes;
    ms::MSExperiment one;
    one.spectra.push_back(sp[4]);
    const auto wr = ms::MzmlWriter::writeBytes(one, bytes);
    CHECK(wr.ok && bytes.contains("accession=\"MS:1000041\" name=\"charge state\" value=\"2\""),
          "MSP precursor charge is written as MS:1000041");
}

static void test_exportProvenanceAndIdWarnings() {
    std::printf("--- Test 10: export reports dropped provenance and regenerated IDs ---\n");
    auto exp = makeTwoSpectrumExperiment();
    QByteArray bytes;
    const auto clean = ms::MzmlWriter::writeBytes(exp, bytes);
    CHECK(clean.ok && clean.metadataLossWarnings.isEmpty(), "export with no provenance and unique IDs has no warnings");

    exp.softwareProvenance = {QStringLiteral("OpenMS (3.1.0)")};
    exp.processingProvenance = {QStringLiteral("Peak picking")};
    exp.spectra[1].id = exp.spectra[0].id;
    const auto res = ms::MzmlWriter::writeBytes(exp, bytes);
    CHECK(res.ok && anyContains(res.metadataLossWarnings, QStringLiteral("OpenMS (3.1.0)")) &&
              anyContains(res.metadataLossWarnings, QStringLiteral("software provenance")),
          "non-empty software provenance is reported as not written");
    CHECK(anyContains(res.metadataLossWarnings, QStringLiteral("Peak picking")),
          "non-empty processing provenance is reported as not written");
    CHECK(anyContains(res.metadataLossWarnings, QStringLiteral("2 spectrum ID(s) were regenerated")),
          "regenerated duplicate spectrum IDs are counted in a warning");
}

static void test_indexedOffsetsAndChecksum() {
    std::printf("--- Test 11: indexListOffset and spectrum offsets point at element starts ---\n");
    QByteArray bytes;
    ms::MSExportOptions opts;
    opts.indexed = true;
    const auto wr = ms::MzmlWriter::writeBytes(makeTwoSpectrumExperiment(), bytes, opts);
    CHECK(wr.ok, "indexed export succeeds");
    const QByteArray tag = "<indexListOffset>";
    const qsizetype t = bytes.indexOf(tag);
    bool ok = false;
    const qsizetype listOffset = t < 0 ? -1 : bytes.mid(t + tag.size()).split('<').first().toLongLong(&ok);
    CHECK(ok && listOffset > 0 && bytes.mid(listOffset).startsWith("<indexList"),
          "indexListOffset points at '<indexList'");
    for (int i = 1; i <= 2; ++i) {
        const QByteArray offTag = "<offset idRef=\"scan=" + QByteArray::number(i) + "\">";
        const qsizetype o = bytes.indexOf(offTag);
        bool offOk = false;
        const qsizetype off = o < 0 ? -1 : bytes.mid(o + offTag.size()).split('<').first().toLongLong(&offOk);
        CHECK(offOk && off > 0 && bytes.mid(off).startsWith("<spectrum"), "spectrum offset points at '<spectrum'");
    }
    const QByteArray csTag = "<fileChecksum>";
    const qsizetype cs = bytes.indexOf(csTag);
    const QByteArray expected = QCryptographicHash::hash(bytes.left(cs + csTag.size()), QCryptographicHash::Sha1).toHex();
    CHECK(cs > 0 && bytes.mid(cs + csTag.size(), expected.size()) == expected, "SHA-1 file checksum is still correct");
}

static void test_cancellationAndStaleImports() {
    std::printf("--- Test 12: cancelled readers and stale async imports ---\n");
    std::atomic<bool> cancelled{true};
    const auto mz = ms::MzmlReader::readBytes(QByteArrayLiteral("<mzML xmlns=\"http://psi.hupo.org/ms/mzml\"></mzML>"),
                                              QStringLiteral("c.mzML"), &cancelled);
    CHECK(!mz.ok && mz.error.contains(QStringLiteral("cancelled"), Qt::CaseInsensitive) && mz.experiment.spectra.empty(),
          "mzML reader with a pre-set cancel flag returns the cancelled error and no spectra");
    const auto mg = ms::MgfReader::readBytes(QByteArrayLiteral("BEGIN IONS\n100 10\nEND IONS\n"), QString(), &cancelled);
    const auto mp = ms::MspReader::readBytes(QByteArrayLiteral("Name: a\nNum Peaks: 1\n50 10\n"), QString(), &cancelled);
    CHECK(!mg.ok && mg.error.contains(QStringLiteral("cancelled"), Qt::CaseInsensitive) && mg.experiment.spectra.empty() &&
              !mp.ok && mp.error.contains(QStringLiteral("cancelled"), Qt::CaseInsensitive) && mp.experiment.spectra.empty(),
          "MGF and MSP readers with a pre-set cancel flag return the cancelled error and no spectra");

    // Two imports started back to back: only the second one may be applied.
    QTemporaryDir dir;
    const QString pathA = dir.filePath(QStringLiteral("first.mgf"));
    const QString pathB = dir.filePath(QStringLiteral("second.mgf"));
    {
        QFile a(pathA);
        QFile b(pathB);
        if (a.open(QIODevice::WriteOnly)) a.write("BEGIN IONS\nPEPMASS=250.12\n100.05 100.0\nEND IONS\n");
        if (b.open(QIODevice::WriteOnly)) {
            b.write("BEGIN IONS\nPEPMASS=250.12\n100.05 100.0\n150.08 1000.0\n200.11 40.0\nEND IONS\n");
        }
    }
    MSFacade facade;
    QEventLoop loop;
    int finishedCount = 0;
    bool lastOk = false;
    QObject::connect(&facade, &MSFacade::importFinished, &loop, [&](bool ok, const QString&) {
        ++finishedCount;
        lastOk = ok;
        loop.quit();
    });
    QTimer::singleShot(5000, &loop, &QEventLoop::quit);
    facade.importFromUrl(QUrl::fromLocalFile(pathA));
    facade.importFromUrl(QUrl::fromLocalFile(pathB));
    loop.exec();
    // Let any stale first-import result that was already queued be delivered (and ignored).
    QEventLoop settle;
    QTimer::singleShot(300, &settle, &QEventLoop::quit);
    settle.exec();
    CHECK(finishedCount == 1 && lastOk && facade.hasExperiment() && facade.peakModel()->totalPeakCount() == 3,
          "only the second of two back-to-back imports is applied and reported");
}

static void test_importExportRobustness() {
    std::printf("--- Test 9: tolerant CHARGE, RTINSECONDS exponent, hour unit, 32-bit promotion, empty mzML ---\n");
    // CHARGE=0 / empty are unknown, not fatal
    const auto mgf = ms::MgfReader::readBytes(QByteArrayLiteral(
        "BEGIN IONS\nPEPMASS=500\nCHARGE=0\n100 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=500\nCHARGE=\n100 10\nEND IONS\n"
        "BEGIN IONS\nPEPMASS=500\nCHARGE=2+\nRTINSECONDS=1.5e-3\n100 10\nEND IONS\n"));
    CHECK(mgf.ok && mgf.experiment.spectra.size() == 3, "MGF with CHARGE=0 and empty CHARGE imports");
    if (mgf.ok && mgf.experiment.spectra.size() == 3) {
        const auto& sp = mgf.experiment.spectra;
        CHECK(!sp[0].precursors[0].hasChargeState && !sp[1].precursors[0].hasChargeState &&
                  sp[2].precursors[0].hasChargeState && sp[2].precursors[0].chargeState == 2,
              "CHARGE=0 and empty CHARGE leave the charge unknown; real charges are kept");
        CHECK(anyContainsWarning(mgf.warnings, QStringLiteral("2 CHARGE")), "unknown CHARGE values are reported once");
        // An unknown charge must not keep the polarity of an earlier signed charge.
        const auto pol = ms::MgfReader::readBytes(QByteArrayLiteral(
            "CHARGE=2+\n"
            "BEGIN IONS\nPEPMASS=500\nCHARGE=0\n100 10\nEND IONS\n"
            "CHARGE=0\n"
            "BEGIN IONS\nPEPMASS=500\n100 10\nEND IONS\n"));
        CHECK(pol.ok && pol.experiment.spectra.size() == 2 &&
                  pol.experiment.spectra[0].polarity == ms::MSPolarity::Unknown &&
                  pol.experiment.spectra[1].polarity == ms::MSPolarity::Unknown,
              "CHARGE=0 (local or global) clears the inherited polarity");
        // The charge field of PEPMASS follows the same rule as CHARGE.
        const auto pep = ms::MgfReader::readBytes(QByteArrayLiteral(
            "BEGIN IONS\nPEPMASS=445.12 1000 0\n100 10\nEND IONS\n"
            "BEGIN IONS\nPEPMASS=445.12 1000 2+\n100 10\nEND IONS\n"));
        CHECK(pep.ok && pep.experiment.spectra.size() == 2 &&
                  !pep.experiment.spectra[0].precursors[0].hasChargeState &&
                  pep.experiment.spectra[1].precursors[0].hasChargeState &&
                  pep.experiment.spectra[1].precursors[0].chargeState == 2,
              "PEPMASS with charge 0 imports with the charge unknown");
        // A global CHARGE must not replace an explicit unknown charge in PEPMASS.
        const auto pepGlobal = ms::MgfReader::readBytes(QByteArrayLiteral(
            "CHARGE=2+\n"
            "BEGIN IONS\nPEPMASS=445.12 1000 0\n100 10\nEND IONS\n"
            "BEGIN IONS\nPEPMASS=445.12 1000\n100 10\nEND IONS\n"
            "BEGIN IONS\nPEPMASS=445.12 1000 0\nCHARGE=3+\n100 10\nEND IONS\n"
            "BEGIN IONS\nCHARGE=3+\nPEPMASS=445.12 1000 0\n100 10\nEND IONS\n"));
        CHECK(pepGlobal.ok && pepGlobal.experiment.spectra.size() == 4 &&
                  !pepGlobal.experiment.spectra[0].precursors[0].hasChargeState &&
                  pepGlobal.experiment.spectra[1].precursors[0].chargeState == 2 &&
                  pepGlobal.experiment.spectra[2].precursors[0].chargeState == 3 &&
                  pepGlobal.experiment.spectra[3].precursors[0].chargeState == 3,
              "PEPMASS charge 0 stays unknown under a global CHARGE; a CHARGE line in the block applies in either order");
        // A charge without a sign in a negative-mode file is negative.
        const auto neg = ms::MgfReader::readBytes(QByteArrayLiteral(
            "CHARGE=2-\n"
            "BEGIN IONS\nPEPMASS=300.1 500 3\n100 10\nEND IONS\n"
            "BEGIN IONS\nPEPMASS=300.1\nCHARGE=1\n100 10\nEND IONS\n"
            "BEGIN IONS\nPEPMASS=300.1 500 3+\n100 10\nEND IONS\n"
            "CHARGE=0\n"
            "BEGIN IONS\nPEPMASS=300.1 500 3\nCHARGE=2-\n100 10\nEND IONS\n"
            "BEGIN IONS\nPEPMASS=300.1 500 3\n100 10\nEND IONS\n"));
        CHECK(neg.ok && neg.experiment.spectra.size() == 5 &&
                  neg.experiment.spectra[3].precursors[0].chargeState == -3 &&
                  neg.experiment.spectra[4].precursors[0].chargeState == 3 &&
                  neg.experiment.spectra[4].polarity == ms::MSPolarity::Unknown &&
                  neg.experiment.spectra[0].precursors[0].chargeState == -3 &&
                  neg.experiment.spectra[0].polarity == ms::MSPolarity::Negative &&
                  neg.experiment.spectra[1].precursors[0].chargeState == -1 &&
                  neg.experiment.spectra[2].precursors[0].chargeState == 3 &&
                  neg.experiment.spectra[2].polarity == ms::MSPolarity::Positive,
              "an unsigned charge follows a negative global CHARGE; a signed one overrides it");
        CHECK(sp[2].hasRetentionTime && std::abs(sp[2].retentionTimeSeconds - 0.0015) < 1e-12,
              "RTINSECONDS=1.5e-3 parses as an exponent, not a range");
    }
    const auto mgfRange = ms::MgfReader::readBytes(QByteArrayLiteral(
        "BEGIN IONS\nPEPMASS=500\nRTINSECONDS=10-20\n100 10\nEND IONS\n"));
    CHECK(mgfRange.ok && mgfRange.experiment.spectra[0].retentionTimeSeconds == 10.0,
          "RTINSECONDS range still uses the first value");

    // Signed PEPMASS before CHARGE=0 keeps its Positive polarity regardless of order.
    const auto pepPol = ms::MgfReader::readBytes(QByteArrayLiteral(
        "BEGIN IONS\nPEPMASS=500 90 2+\nCHARGE=0\n100 10\nEND IONS\n"));
    CHECK(pepPol.ok && pepPol.experiment.spectra.size() == 1 &&
              pepPol.experiment.spectra[0].polarity == ms::MSPolarity::Positive &&
              pepPol.experiment.spectra[0].precursors[0].hasChargeState &&
              pepPol.experiment.spectra[0].precursors[0].chargeState == 2,
          "signed PEPMASS before CHARGE=0 preserves Positive polarity");

    // Scan start time in hours
    const QByteArray hourXml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"0\">"
        "<cvParam accession=\"MS:1000511\" value=\"1\"/>"
        "<scanList count=\"1\"><scan><cvParam accession=\"MS:1000016\" name=\"scan start time\" value=\"0.5\""
        " unitCvRef=\"UO\" unitAccession=\"UO:0000032\" unitName=\"hour\"/></scan></scanList>"
        "</spectrum></spectrumList></run></mzML>");
    const auto hourRes = ms::MzmlReader::readBytes(hourXml);
    CHECK(hourRes.ok && hourRes.experiment.spectra.size() == 1 &&
              std::abs(hourRes.experiment.spectra[0].retentionTimeSeconds - 1800.0) < 1e-9,
          "scan start time in hours is converted to seconds");

    // mzML with zero spectra warns but stays ok
    const auto empty = ms::MzmlReader::readBytes(QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"0\"></spectrumList></run></mzML>"));
    CHECK(empty.ok && empty.experiment.spectra.empty() && anyContainsWarning(empty.warnings, QStringLiteral("no spectra")),
          "mzML with zero spectra imports with a 'no spectra' warning");

    // #13: PEPMASS explicit charge 0 suppresses global inheritance on that precursor only
    const auto perPrec = ms::MgfReader::readBytes(QByteArrayLiteral(
        "CHARGE=2+\nBEGIN IONS\nPEPMASS=500 90 0\nPEPMASS=600 80\n100 10\nEND IONS\n"));
    CHECK(perPrec.ok && perPrec.experiment.spectra.size() == 1 &&
              perPrec.experiment.spectra[0].precursors.size() == 2 &&
              !perPrec.experiment.spectra[0].precursors[0].hasChargeState &&
              perPrec.experiment.spectra[0].precursors[1].hasChargeState &&
              perPrec.experiment.spectra[0].precursors[1].chargeState == 2,
          "MGF PEPMASS charge=0 suppresses default charge on first precursor without clearing second precursor");

    // #14: global negative CHARGE before CHARGE-less block without PEPMASS sets Negative polarity
    const auto negSynth = ms::MgfReader::readBytes(QByteArrayLiteral(
        "CHARGE=2-\nBEGIN IONS\n100 10\nEND IONS\n"));
    CHECK(negSynth.ok && negSynth.experiment.spectra.size() == 1 &&
              negSynth.experiment.spectra[0].polarity == ms::MSPolarity::Negative,
          "MGF global negative CHARGE propagates Negative polarity into synthetic precursor");

    // #15: duplicate conflicting collision energy CVs in mzML keep the first and warn
    const QByteArray dupCeXml = QByteArrayLiteral(
        "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"1\">"
        "<spectrum index=\"0\" id=\"scan=1\" defaultArrayLength=\"0\">"
        "<precursorList count=\"1\"><precursor><activation>"
        "<cvParam accession=\"MS:1000045\" name=\"collision energy\" value=\"25\" unitAccession=\"UO:0000266\" unitName=\"electronvolt\"/>"
        "<cvParam accession=\"MS:1000509\" name=\"activation energy\" value=\"1.5\" unitAccession=\"UO:0000218\" unitName=\"volt\"/>"
        "</activation></precursor></precursorList>"
        "</spectrum></spectrumList></run></mzML>");
    const auto dupCe = ms::MzmlReader::readBytes(dupCeXml);
    CHECK(dupCe.ok && dupCe.experiment.spectra.size() == 1 &&
              dupCe.experiment.spectra[0].precursors.size() == 1 &&
              dupCe.experiment.spectra[0].precursors[0].hasCollisionEnergy &&
              std::abs(dupCe.experiment.spectra[0].precursors[0].collisionEnergy - 25.0) < 1e-9 &&
              dupCe.experiment.spectra[0].precursors[0].collisionEnergyUnit == QLatin1String("eV") &&
              !dupCe.warnings.isEmpty(),
          "mzML conflicting collision energy CV keeps first value and emits warning");
}

static void test_negativeIntensitiesAreClamped() {
    std::printf("--- Test 13: negative intensities are set to 0 with a warning ---\n");
    const auto mzml = [](const std::vector<double>& mz, const std::vector<double>& intensity) {
        const auto array = [](const char* kind, const std::vector<double>& values) {
            return QByteArrayLiteral("<binaryDataArray><cvParam accession=\"MS:1000523\"/>"
                                     "<cvParam accession=\"MS:1000576\"/><cvParam accession=\"") +
                   kind + QByteArrayLiteral("\"/><binary>") + makeRawFloatBytes(values, true, false) +
                   QByteArrayLiteral("</binary></binaryDataArray>");
        };
        QByteArray spectra;
        for (int scan = 1; scan <= 2; ++scan) {
            spectra += "<spectrum index=\"" + QByteArray::number(scan - 1) + "\" id=\"scan=" +
                       QByteArray::number(scan) + "\" defaultArrayLength=\"" +
                       QByteArray::number(static_cast<int>(mz.size())) +
                       "\"><cvParam accession=\"MS:1000511\" value=\"2\"/><precursorList count=\"1\"><precursor>"
                       "<selectedIonList count=\"1\"><selectedIon><cvParam accession=\"MS:1000744\" value=\"400.2\"/>"
                       "<cvParam accession=\"MS:1000042\" value=\"-3\"/></selectedIon></selectedIonList>"
                       "</precursor></precursorList><binaryDataArrayList count=\"2\">" +
                       array("MS:1000514", mz) + array("MS:1000515", intensity) +
                       "</binaryDataArrayList></spectrum>";
        }
        return "<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"2\">" + spectra +
               "</spectrumList></run></mzML>";
    };
    const auto clamped = [](const ms::MSIOResult& r, const QString& warning) {
        if (!r.ok || r.experiment.spectra.empty() || r.warnings.filter(warning).size() != 1) return false;
        const auto& peaks = r.experiment.spectra.front().peaks;
        return peaks.size() == 3 && peaks[0].intensity == 10.0 && peaks[1].mz == 200.0 &&
               peaks[1].intensity == 0.0 && peaks[2].intensity == 5.0;
    };

    const auto mz = ms::MzmlReader::readBytes(mzml({100.0, 200.0, 300.0}, {10.0, -0.5, 5.0}));
    CHECK(clamped(mz, QStringLiteral("mzML: 4 negative intensity value(s)")) &&
              mz.experiment.spectra.front().precursors.front().peakIntensity == 0.0,
          "mzML: negative peak and precursor intensities become 0, with one warning for the whole file");
    const auto mgf = ms::MgfReader::readBytes(
        QByteArrayLiteral("BEGIN IONS\nPEPMASS=400.2 -3\n100 10\n200 -0.5\n300 5\nEND IONS\n"));
    CHECK(clamped(mgf, QStringLiteral("MGF: 2 negative intensity value(s)")) &&
              mgf.experiment.spectra.front().precursors.front().peakIntensity == 0.0,
          "MGF: negative peak and PEPMASS intensities become 0, with a warning");
    const auto msp = ms::MspReader::readBytes(
        QByteArrayLiteral("Name: X\nNum Peaks: 3\n100 10; 200 -0.5; 300 5\n"));
    CHECK(clamped(msp, QStringLiteral("MSP: 1 negative intensity value(s)")),
          "MSP: a negative intensity becomes 0, with a warning");
    const auto dta = ms::DtaReader::readBytes(QByteArrayLiteral("1001.5 2\n100 10\n200 -0.5\n300 5\n"));
    CHECK(clamped(dta, QStringLiteral("DTA: 1 negative intensity value(s)")),
          "DTA: a negative intensity becomes 0, with a warning");

    CHECK(!ms::MzmlReader::readBytes(mzml({-100.0, 200.0}, {10.0, 5.0})).ok, "mzML: a negative m/z is refused");
    CHECK(!ms::MgfReader::readBytes(QByteArrayLiteral("BEGIN IONS\nPEPMASS=400.2\n-100 10\nEND IONS\n")).ok,
          "MGF: a negative m/z is refused");
    CHECK(!ms::MspReader::readBytes(QByteArrayLiteral("Name: X\nNum Peaks: 1\n-100 10\n")).ok,
          "MSP: a negative m/z is refused");
    CHECK(!ms::DtaReader::readBytes(QByteArrayLiteral("1001.5 2\n-100 10\n")).ok, "DTA: a negative m/z is refused");

    // The summary values of the file follow the clamped peaks.
    const auto withSummary = [&mzml](const std::vector<double>& intensity, const QByteArray& basePeak, const QByteArray& tic) {
        QByteArray xml = mzml({100.0, 200.0, 300.0}, intensity);
        xml.replace("<precursorList", "<cvParam accession=\"MS:1000505\" value=\"" + basePeak + "\"/>"
                                      "<cvParam accession=\"MS:1000285\" value=\"" + tic + "\"/><precursorList");
        return ms::MzmlReader::readBytes(xml);
    };
    const auto negative = withSummary({-2.0, -5.0, -3.0}, "-2", "-10");
    CHECK(negative.ok && negative.experiment.spectra.front().basePeakIntensity == 0.0 &&
              negative.experiment.spectra.front().tic == 0.0,
          "mzML: a negative base peak intensity and total ion current are not kept");
    const auto positive = withSummary({10.0, -0.5, 5.0}, "11", "14.5");
    CHECK(positive.ok && positive.experiment.spectra.front().basePeakIntensity == 11.0 &&
              positive.experiment.spectra.front().tic == 14.5,
          "mzML: a valid summary value of the file is kept");

    const auto clean = ms::DtaReader::readBytes(QByteArrayLiteral("1001.5 2\n100 10\n200 0\n"));
    CHECK(clean.ok && !anyContainsWarning(clean.warnings, QStringLiteral("negative")),
          "a file without negative intensities gets no such warning");
}

static void test_skippedArraysAreCounted() {
    std::printf("--- Test 14: arrays skipped in every scan give one warning per reason ---\n");
    const auto array = [](const QByteArray& params, const QByteArray& binary) {
        return "<binaryDataArray>" + params + binary + "</binaryDataArray>";
    };
    const auto cv = [](const char* accession) { return QByteArray("<cvParam accession=\"") + accession + "\" name=\"n\"/>"; };
    const QByteArray plain = cv("MS:1000523") + cv("MS:1000576");
    const QByteArray one = "<binary>" + makeRawFloatBytes({1.0}, true, false) + "</binary>";
    QByteArray spectra;
    const int scans = 200;
    for (int i = 0; i < scans; ++i) {
        spectra += "<spectrum index=\"" + QByteArray::number(i) + "\" id=\"scan=" + QByteArray::number(i + 1) +
                   "\" defaultArrayLength=\"1\"><cvParam accession=\"MS:1000511\" value=\"1\"/><binaryDataArrayList count=\"6\">" +
                   array(plain + cv("MS:1000514"), one) + array(plain + cv("MS:1000515"), one) + array(plain, one) +
                   array(cv("MS:1002314") + cv("MS:1000517"), "<binary>AAAA</binary>") +
                   array(plain + cv("MS:1000516"), QByteArray()) +
                   array(plain + cv("MS:1000517"), "<binary>@@@CORRUPT@@@</binary>") + "</binaryDataArrayList></spectrum>";
    }
    const auto r = ms::MzmlReader::readBytes("<?xml version=\"1.0\"?><mzML><run><spectrumList count=\"200\">" + spectra +
                                             "</spectrumList></run></mzML>");
    CHECK(r.ok && r.experiment.spectra.size() == scans, "every scan is imported");
    CHECK(r.warnings.filter(QStringLiteral("skipped")).size() == 4, "one warning for each of the four reasons");
    CHECK(r.warnings.filter(QStringLiteral("skipped")).filter(QStringLiteral("200 ")).filter(QStringLiteral("scan=1'")).size() == 4,
          "each gives the count and the first spectrum");
}

int main(int argc, char** argv) {
    QGuiApplication app(argc, argv);
    test_mzmlEncodingsAndRefParamGroups();
    test_mzmlStrictRejections();
    test_mgfDtaMspAndMetadataLoss();
    test_mgfPrecursorsAndMzmlExport();
    test_msFacadeAsyncAndPeakModel();
    test_postMergeSweepRegressions();
    test_mzmlImportWarnings();
    test_collisionEnergyUnits();
    test_mgfUnsignedChargePolarity();
    test_mspChargeParsing();
    test_exportProvenanceAndIdWarnings();
    test_indexedOffsetsAndChecksum();
    test_cancellationAndStaleImports();
    test_importExportRobustness();
    test_negativeIntensitiesAreClamped();
    test_skippedArraysAreCounted();

    std::printf("\nSummary: %d passed, %d failed.\n", g_pass, g_fail);
    return g_fail == 0 ? 0 : 1;
}
