#include "MSFacade.h"
#include "SpectrumPlotItem.h"

#include "SpectrumIO.h"
#include <QCoreApplication>
#include <QFileInfo>
#include <QMetaObject>
#include <QQmlEngine>
#include <QtConcurrent>
#include <algorithm>
#include <cmath>

// ============================================================================
// MSPeakListModel
// ============================================================================

MSPeakListModel::MSPeakListModel(QObject* parent)
    : QAbstractListModel(parent) {
}

int MSPeakListModel::rowCount(const QModelIndex& parent) const {
    if (parent.isValid()) return 0;
    return static_cast<int>(m_filteredIndices.size());
}

QVariant MSPeakListModel::data(const QModelIndex& index, int role) const {
    if (!index.isValid() || !m_spectrum) return {};
    const int row = index.row();
    if (row < 0 || row >= static_cast<int>(m_filteredIndices.size())) return {};

    const ms::MSPeak& pk = m_spectrum->peaks[m_filteredIndices[static_cast<size_t>(row)]];
    switch (role) {
        case PeakIdRole: return pk.id;
        case MzRole: return pk.mz;
        case IntensityRole: return pk.intensity;
        case RelIntensityRole: return (m_maxIntensity > 0.0) ? (pk.intensity / m_maxIntensity) * 100.0 : 0.0;
        default: return {};
    }
}

QHash<int, QByteArray> MSPeakListModel::roleNames() const {
    return {
        {PeakIdRole, QByteArrayLiteral("peakId")},
        {MzRole, QByteArrayLiteral("mz")},
        {IntensityRole, QByteArrayLiteral("intensity")},
        {RelIntensityRole, QByteArrayLiteral("relIntensity")}
    };
}

void MSPeakListModel::setSpectrum(std::shared_ptr<const ms::MSSpectrum> spectrum) {
    m_spectrum = std::move(spectrum);
    m_maxIntensity = 1.0;
    if (m_spectrum) {
        double maxI = 0.0;
        for (const ms::MSPeak& pk : m_spectrum->peaks) {
            if (pk.intensity > maxI) maxI = pk.intensity;
        }
        if (maxI > 0.0) m_maxIntensity = maxI;
    }
    rebuildView();
}

void MSPeakListModel::setFilterAndSort(double minRelIntensityPct,
                                       bool sortByIntensityDesc,
                                       const QString& mzFilterText) {
    const QString trimmed = mzFilterText.trimmed();
    if (std::abs(m_minRelIntensityPct - minRelIntensityPct) < 1e-6 &&
        m_sortByIntensityDesc == sortByIntensityDesc &&
        m_mzFilterText == trimmed) {
        return;
    }
    m_minRelIntensityPct = std::max(0.0, minRelIntensityPct);
    m_sortByIntensityDesc = sortByIntensityDesc;
    m_mzFilterText = trimmed;
    rebuildView();
}

int MSPeakListModel::totalPeakCount() const {
    return m_spectrum ? static_cast<int>(m_spectrum->peaks.size()) : 0;
}

int MSPeakListModel::rowForPeakId(qint64 peakId) const {
    if (!m_spectrum || peakId < 0) return -1;
    for (size_t r = 0; r < m_filteredIndices.size(); ++r) {
        if (m_spectrum->peaks[m_filteredIndices[r]].id == peakId) {
            return static_cast<int>(r);
        }
    }
    return -1;
}

QVariantMap MSPeakListModel::peakAtRow(int row) const {
    QVariantMap out;
    if (!m_spectrum || row < 0 || row >= static_cast<int>(m_filteredIndices.size())) return out;
    const ms::MSPeak& pk = m_spectrum->peaks[m_filteredIndices[static_cast<size_t>(row)]];
    out.insert(QStringLiteral("peakId"), pk.id);
    out.insert(QStringLiteral("mz"), pk.mz);
    out.insert(QStringLiteral("intensity"), pk.intensity);
    out.insert(QStringLiteral("relIntensity"), (m_maxIntensity > 0.0) ? (pk.intensity / m_maxIntensity) * 100.0 : 0.0);
    return out;
}

void MSPeakListModel::rebuildView() {
    beginResetModel();
    m_filteredIndices.clear();

    if (m_spectrum && !m_spectrum->peaks.empty()) {
        bool hasRange = false;
        double minMz = 0.0;
        double maxMz = 1e18;
        // Comma is accepted as decimal separator; unparseable text applies no filter.
        QString filterText = m_mzFilterText;
        filterText.replace(QLatin1Char(','), QLatin1Char('.'));
        if (!filterText.isEmpty()) {
            qsizetype dashPos = -1;
            for (qsizetype ci = 1; ci < filterText.size(); ++ci) {
                if (filterText[ci] == QLatin1Char('-')) {
                    const QChar prev = filterText[ci - 1];
                    if (prev != QLatin1Char('e') && prev != QLatin1Char('E')) {
                        dashPos = ci;
                        break;
                    }
                }
            }
            if (dashPos > 0) {
                bool ok1 = false, ok2 = false;
                const double a = filterText.left(dashPos).trimmed().toDouble(&ok1);
                const double b = filterText.mid(dashPos + 1).trimmed().toDouble(&ok2);
                if (ok1 && ok2 && std::isfinite(a) && std::isfinite(b)) {
                    minMz = std::min(a, b);
                    maxMz = std::max(a, b);
                    hasRange = true;
                }
            }
            if (!hasRange) {
                bool ok = false;
                const double target = filterText.trimmed().toDouble(&ok);
                if (ok && std::isfinite(target)) {
                    minMz = target - 0.5;
                    maxMz = target + 0.5;
                    hasRange = true;
                }
            }
        }

        const double minAbsInt = (m_minRelIntensityPct / 100.0) * m_maxIntensity;
        const double intTol = (m_minRelIntensityPct > 0.0) ? std::max(1e-300, minAbsInt * 1e-9) : 0.0;
        m_filteredIndices.reserve(m_spectrum->peaks.size());
        for (size_t i = 0; i < m_spectrum->peaks.size(); ++i) {
            const ms::MSPeak& pk = m_spectrum->peaks[i];
            if (m_minRelIntensityPct > 0.0 && (pk.intensity + intTol < minAbsInt)) continue;
            if (hasRange && (pk.mz < minMz || pk.mz > maxMz)) continue;
            m_filteredIndices.push_back(i);
        }

        if (m_sortByIntensityDesc) {
            std::sort(m_filteredIndices.begin(), m_filteredIndices.end(),
                      [this](size_t a, size_t b) {
                          const ms::MSPeak& pa = m_spectrum->peaks[a];
                          const ms::MSPeak& pb = m_spectrum->peaks[b];
                          if (pa.intensity != pb.intensity) return pa.intensity > pb.intensity;
                          return pa.mz < pb.mz;
                      });
        } else {
            std::sort(m_filteredIndices.begin(), m_filteredIndices.end(),
                      [this](size_t a, size_t b) {
                          return m_spectrum->peaks[a].mz < m_spectrum->peaks[b].mz;
                      });
        }
    }

    endResetModel();
    emit modelUpdated();
}

// ============================================================================
// MSFacade
// ============================================================================

MSFacade::MSFacade(QObject* parent)
    : QObject(parent)
    , m_peakModel(new MSPeakListModel(this)) {
    QQmlEngine::setObjectOwnership(this, QQmlEngine::CppOwnership);
    QQmlEngine::setObjectOwnership(m_peakModel, QQmlEngine::CppOwnership);
}

MSFacade::~MSFacade() {
    attachPlotItem(nullptr);
    cancelActiveJob();
}

void MSFacade::cancelActiveJob() {
    ++m_jobGeneration;
    if (m_activeCancelToken) {
        m_activeCancelToken->store(true, std::memory_order_relaxed);
        m_activeCancelToken.reset();
    }
    const bool wasBusy = m_busy;
    m_busy = false;
    const bool hadStatus = !m_statusMessage.isEmpty();
    if (wasBusy) {
        m_statusMessage.clear();
        emit busyChanged();
        if (hadStatus) {
            emit statusChanged();
        }
    }
}

void MSFacade::clearExperiment() {
    cancelActiveJob();
    m_experiment.reset();
    m_activeSpectrumPtr.reset();
    m_experimentSummary.clear();
    m_scanList.clear();
    m_activeScanIndex = -1;
    m_activeScanSummary.clear();
    m_selectedPeakId = -1;
    m_lastError.clear();
    m_warnings.clear();
    m_statusMessage.clear();

    m_peakModel->setSpectrum(nullptr);
    if (m_plotItem) {
        m_plotItem->setSpectrum(nullptr);
    }

    emit experimentChanged();
    emit activeScanChanged();
    emit selectedPeakIdChanged();
    emit statusChanged();
}

void MSFacade::setExperimentDirect(ms::MSExperiment experiment, const QStringList& importWarnings) {
    cancelActiveJob();
    m_experiment = std::make_shared<ms::MSExperiment>(std::move(experiment));
    m_lastError.clear();
    m_warnings = importWarnings;
    m_statusMessage = QStringLiteral("Loaded %1 scan(s) from %2")
                          .arg(m_experiment->spectra.size())
                          .arg(m_experiment->sourceFormat);
    rebuildPresentationModels();
    m_activeScanIndex = m_experiment->spectra.empty() ? -1 : 0;
    syncActiveScan();

    emit experimentChanged();
    emit activeScanChanged();
    emit statusChanged();
}

void MSFacade::setActiveScanIndex(int idx) {
    if (!m_experiment || idx < 0 || idx >= static_cast<int>(m_experiment->spectra.size())) return;
    if (m_activeScanIndex == idx) return;
    m_activeScanIndex = idx;
    syncActiveScan();
    emit activeScanChanged();
}

void MSFacade::setSelectedPeakId(qint64 peakId) {
    if (m_selectedPeakId == peakId) return;
    m_selectedPeakId = peakId;
    if (m_plotItem) {
        m_plotItem->setSelectedPeakId(peakId);
    }
    emit selectedPeakIdChanged();
}

void MSFacade::attachPlotItem(SpectrumPlotItem* plotItem) {
    if (m_plotItem == plotItem && (!plotItem || plotItem->attachedFacade() == this)) {
        return;
    }
    if (m_plotItem) {
        disconnect(m_plotItem, nullptr, this, nullptr);
        if (m_plotItem->attachedFacade() == this) {
            m_plotItem->setAttachedFacade(nullptr);
            m_plotItem->setSpectrum(nullptr);
        }
        m_plotItem = nullptr;
    }
    if (!plotItem) {
        return;
    }
    if (MSFacade* prevOwner = plotItem->attachedFacade(); prevOwner && prevOwner != this) {
        prevOwner->attachPlotItem(nullptr);
    }
    const qint64 savedSelectedId = m_selectedPeakId;
    m_plotItem = plotItem;
    m_plotItem->setAttachedFacade(this);
    m_plotItem->setSpectrum(m_activeSpectrumPtr);
    m_plotItem->setSelectedPeakId(savedSelectedId);
    connect(m_plotItem, &SpectrumPlotItem::selectedPeakIdChanged, this, [this]() {
        if (m_plotItem && m_selectedPeakId != m_plotItem->selectedPeakId()) {
            m_selectedPeakId = m_plotItem->selectedPeakId();
            emit selectedPeakIdChanged();
        }
    });
}

void MSFacade::setPeakFilter(double minRelIntensityPct,
                             bool sortByIntensityDesc,
                             const QString& mzFilterText) {
    m_peakModel->setFilterAndSort(minRelIntensityPct, sortByIntensityDesc, mzFilterText);
}

void MSFacade::importFromUrl(const QUrl& fileUrl) {
    cancelActiveJob();

    const uint64_t gen = ++m_jobGeneration;
    auto cancelToken = std::make_shared<std::atomic<bool>>(false);
    m_activeCancelToken = cancelToken;

    m_busy = true;
    m_lastError.clear();
    m_warnings.clear();
    const QString fileName = fileUrl.isLocalFile()
        ? QFileInfo(fileUrl.toLocalFile()).fileName()
        : fileUrl.toString();
    m_statusMessage = QStringLiteral("Importing %1…").arg(fileName);
    emit busyChanged();
    emit statusChanged();

    QPointer<MSFacade> self(this);
    (void)QtConcurrent::run([self, fileUrl, gen, cancelToken]() {
        ms::MSIOResult ioRes = ms::SpectrumIO::readUrl(fileUrl, cancelToken.get());
        QCoreApplication* app = QCoreApplication::instance();
        if (!app || cancelToken->load(std::memory_order_relaxed)) return;

        QMetaObject::invokeMethod(app, [self, gen, ioRes = std::move(ioRes)]() mutable {
            if (!self || self->m_jobGeneration != gen) return;
            self->m_busy = false;
            self->m_activeCancelToken.reset();
            emit self->busyChanged();

            if (!ioRes.ok) {
                self->m_lastError = ioRes.error;
                self->m_statusMessage.clear();
                emit self->statusChanged();
                emit self->importFinished(false, ioRes.error);
                return;
            }

            self->m_experiment = std::make_shared<ms::MSExperiment>(std::move(ioRes.experiment));
            self->m_lastError.clear();
            self->m_warnings = ioRes.warnings;
            const QString srcName = self->m_experiment->sourcePath.isEmpty()
                ? self->m_experiment->id
                : QFileInfo(self->m_experiment->sourcePath).fileName();
            self->m_statusMessage = QStringLiteral("Imported %1 (%2, %3 scan%4)")
                                        .arg(srcName,
                                             self->m_experiment->sourceFormat,
                                             QString::number(self->m_experiment->spectra.size()),
                                             self->m_experiment->spectra.size() == 1 ? QString() : QStringLiteral("s"));

            self->rebuildPresentationModels();
            self->m_activeScanIndex = self->m_experiment->spectra.empty() ? -1 : 0;
            self->syncActiveScan();

            emit self->experimentChanged();
            emit self->activeScanChanged();
            emit self->statusChanged();
            emit self->importFinished(true, self->m_statusMessage);
        }, Qt::QueuedConnection);
    });
}

void MSFacade::exportMzmlToUrl(const QUrl& fileUrl,
                               bool zlibCompress,
                               bool use64BitMz,
                               bool indexed) {
    if (!m_experiment || m_experiment->spectra.empty()) {
        m_lastError = QStringLiteral("No spectrum experiment is loaded to export");
        emit statusChanged();
        emit exportFinished(false, m_lastError, {});
        return;
    }

    cancelActiveJob();
    const uint64_t gen = ++m_jobGeneration;
    auto cancelToken = std::make_shared<std::atomic<bool>>(false);
    m_activeCancelToken = cancelToken;

    m_busy = true;
    m_lastError.clear();
    m_warnings.clear();
    m_statusMessage = QStringLiteral("Exporting mzML…");
    emit busyChanged();
    emit statusChanged();

    // Detach shared_ptr snapshot of the experiment for safe worker-thread serialization
    const std::shared_ptr<const ms::MSExperiment> expSnapshot = m_experiment;
    ms::MSExportOptions opts;
    opts.zlibCompress = zlibCompress;
    opts.use64BitMz = use64BitMz;
    opts.use64BitIntensity = false;
    opts.indexed = indexed;

    QPointer<MSFacade> self(this);
    (void)QtConcurrent::run([self, gen, expSnapshot, fileUrl, opts, cancelToken]() {
        ms::MSExportResult expRes = ms::SpectrumIO::writeMzmlUrl(*expSnapshot, fileUrl, opts, cancelToken.get());
        QCoreApplication* app = QCoreApplication::instance();
        if (!app || cancelToken->load(std::memory_order_relaxed)) return;

        QMetaObject::invokeMethod(app, [self, gen, fileUrl, expRes = std::move(expRes)]() mutable {
            if (!self || self->m_jobGeneration != gen) return;
            self->m_busy = false;
            self->m_activeCancelToken.reset();
            emit self->busyChanged();

            if (!expRes.ok) {
                self->m_lastError = expRes.error;
                self->m_statusMessage.clear();
                emit self->statusChanged();
                emit self->exportFinished(false, expRes.error, {});
                return;
            }

            self->m_lastError.clear();
            self->m_warnings = expRes.metadataLossWarnings;
            const QString outName = fileUrl.isLocalFile()
                ? QFileInfo(fileUrl.toLocalFile()).fileName()
                : fileUrl.toString();
            self->m_statusMessage = expRes.metadataLossWarnings.isEmpty()
                ? QStringLiteral("Exported %1").arg(outName)
                : QStringLiteral("Exported %1 (%2 metadata note%3)")
                      .arg(outName)
                      .arg(expRes.metadataLossWarnings.size())
                      .arg(expRes.metadataLossWarnings.size() == 1 ? QString() : QStringLiteral("s"));
            emit self->statusChanged();
            emit self->exportFinished(true, self->m_statusMessage, expRes.metadataLossWarnings);
        }, Qt::QueuedConnection);
    });
}

void MSFacade::rebuildPresentationModels() {
    m_experimentSummary.clear();
    m_scanList.clear();
    if (!m_experiment) return;

    m_experimentSummary.insert(QStringLiteral("id"), m_experiment->id);
    m_experimentSummary.insert(QStringLiteral("sourceFileName"),
                               m_experiment->sourcePath.isEmpty() ? m_experiment->id : QFileInfo(m_experiment->sourcePath).fileName());
    m_experimentSummary.insert(QStringLiteral("sourceFormat"), m_experiment->sourceFormat);
    m_experimentSummary.insert(QStringLiteral("scanCount"), static_cast<int>(m_experiment->spectra.size()));
    m_experimentSummary.insert(QStringLiteral("instrumentModel"), m_experiment->instrumentModel);
    m_experimentSummary.insert(QStringLiteral("software"), m_experiment->softwareProvenance.join(QStringLiteral(", ")));

    for (size_t i = 0; i < m_experiment->spectra.size(); ++i) {
        const ms::MSSpectrum& s = m_experiment->spectra[i];
        QVariantMap row;
        row.insert(QStringLiteral("index"), static_cast<int>(i));
        row.insert(QStringLiteral("id"), s.id);
        row.insert(QStringLiteral("scanNumber"), s.scanNumber);
        row.insert(QStringLiteral("title"), s.title);
        row.insert(QStringLiteral("msLevel"), s.msLevel);
        row.insert(QStringLiteral("polarity"), ms::polarityToString(s.polarity));
        row.insert(QStringLiteral("representation"), ms::representationToString(s.representation));
        row.insert(QStringLiteral("peakCount"), static_cast<int>(s.peaks.size()));
        row.insert(QStringLiteral("hasRt"), s.hasRetentionTime);
        row.insert(QStringLiteral("rtSeconds"), s.retentionTimeSeconds);
        const double precMz = s.precursors.empty() ? 0.0 : s.precursors.front().effectivePrecursorMz();
        row.insert(QStringLiteral("precursorMz"), precMz);

        QString label = QStringLiteral("#%1  MS%2").arg(s.scanNumber > 0 ? s.scanNumber : static_cast<int>(i + 1)).arg(s.msLevel);
        if (s.polarity == ms::MSPolarity::Positive) label += QStringLiteral(" (+)");
        else if (s.polarity == ms::MSPolarity::Negative) label += QStringLiteral(" (-)");
        if (precMz > 0.0) label += QStringLiteral("  Prec %1").arg(QString::number(precMz, 'f', 4));
        if (s.hasRetentionTime) label += QStringLiteral("  RT %1 min").arg(QString::number(s.retentionTimeSeconds / 60.0, 'f', 2));
        if (s.representation == ms::MSSpectrumRepresentation::Profile) label += QStringLiteral("  [Profile]");
        if (!s.title.isEmpty()) label += QStringLiteral(" — ") + s.title.left(48);
        row.insert(QStringLiteral("displayLabel"), label);

        m_scanList.append(row);
    }
}

void MSFacade::syncActiveScan() {
    m_activeScanSummary.clear();
    m_selectedPeakId = -1;

    if (!m_experiment || m_activeScanIndex < 0 ||
        m_activeScanIndex >= static_cast<int>(m_experiment->spectra.size())) {
        m_activeSpectrumPtr.reset();
        m_peakModel->setSpectrum(nullptr);
        if (m_plotItem) m_plotItem->setSpectrum(nullptr);
        emit selectedPeakIdChanged();
        return;
    }

    // Aliasing shared_ptr shares lifetime with m_experiment without copying peak vectors!
    const ms::MSSpectrum* rawSpec = &m_experiment->spectra[static_cast<size_t>(m_activeScanIndex)];
    m_activeSpectrumPtr = std::shared_ptr<const ms::MSSpectrum>(m_experiment, rawSpec);

    m_activeScanSummary.insert(QStringLiteral("id"), rawSpec->id);
    m_activeScanSummary.insert(QStringLiteral("scanNumber"), rawSpec->scanNumber);
    m_activeScanSummary.insert(QStringLiteral("title"), rawSpec->title);
    m_activeScanSummary.insert(QStringLiteral("msLevel"), rawSpec->msLevel);
    m_activeScanSummary.insert(QStringLiteral("polarity"), ms::polarityToString(rawSpec->polarity));
    m_activeScanSummary.insert(QStringLiteral("representation"), ms::representationToString(rawSpec->representation));
    m_activeScanSummary.insert(QStringLiteral("isProfile"), rawSpec->representation == ms::MSSpectrumRepresentation::Profile);
    m_activeScanSummary.insert(QStringLiteral("hasRt"), rawSpec->hasRetentionTime);
    m_activeScanSummary.insert(QStringLiteral("rtSeconds"), rawSpec->retentionTimeSeconds);
    m_activeScanSummary.insert(QStringLiteral("rtMinutes"), rawSpec->retentionTimeSeconds / 60.0);
    m_activeScanSummary.insert(QStringLiteral("peakCount"), static_cast<int>(rawSpec->peaks.size()));
    m_activeScanSummary.insert(QStringLiteral("tic"), rawSpec->tic);
    m_activeScanSummary.insert(QStringLiteral("basePeakMz"), rawSpec->basePeakMz);
    m_activeScanSummary.insert(QStringLiteral("basePeakIntensity"), rawSpec->basePeakIntensity);

    if (!rawSpec->precursors.empty()) {
        const ms::MSPrecursorInfo& pr = rawSpec->precursors.front();
        m_activeScanSummary.insert(QStringLiteral("precursorMz"), pr.effectivePrecursorMz());
        m_activeScanSummary.insert(QStringLiteral("hasPrecursorCharge"), pr.hasChargeState);
        m_activeScanSummary.insert(QStringLiteral("precursorCharge"), pr.chargeState);
        m_activeScanSummary.insert(QStringLiteral("activationMethod"), pr.activationMethod);
        m_activeScanSummary.insert(QStringLiteral("hasCollisionEnergy"), pr.hasCollisionEnergy);
        m_activeScanSummary.insert(QStringLiteral("collisionEnergy"), pr.collisionEnergy);
        m_activeScanSummary.insert(QStringLiteral("collisionEnergyUnit"), pr.collisionEnergyUnit);
    } else {
        m_activeScanSummary.insert(QStringLiteral("precursorMz"), 0.0);
        m_activeScanSummary.insert(QStringLiteral("hasPrecursorCharge"), false);
        m_activeScanSummary.insert(QStringLiteral("precursorCharge"), 0);
        m_activeScanSummary.insert(QStringLiteral("activationMethod"), QString());
        m_activeScanSummary.insert(QStringLiteral("hasCollisionEnergy"), false);
        m_activeScanSummary.insert(QStringLiteral("collisionEnergy"), 0.0);
        m_activeScanSummary.insert(QStringLiteral("collisionEnergyUnit"), QString());
    }

    QStringList metaPairs;
    for (auto it = rawSpec->extraMetadata.cbegin(); it != rawSpec->extraMetadata.cend(); ++it) {
        metaPairs.append(QStringLiteral("%1: %2").arg(it.key(), it.value()));
    }
    m_activeScanSummary.insert(QStringLiteral("extraMetadataCount"), static_cast<int>(rawSpec->extraMetadata.size()));
    m_activeScanSummary.insert(QStringLiteral("extraMetadataSummary"), metaPairs.join(QStringLiteral(" · ")));

    m_peakModel->setSpectrum(m_activeSpectrumPtr);
    if (m_plotItem) {
        m_plotItem->setSpectrum(m_activeSpectrumPtr);
    }
    emit selectedPeakIdChanged();
}
