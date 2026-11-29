#pragma once

#include "MSTypes.h"
#include <QAbstractListModel>

class SpectrumPlotItem;
Q_MOC_INCLUDE("SpectrumPlotItem.h")
#include <QObject>
#include <QPointer>
#include <QStringList>
#include <QUrl>
#include <QVariantList>
#include <QVariantMap>
#include <QtQml/qqml.h>
#include <atomic>
#include <memory>

class MSPeakListModel : public QAbstractListModel {
    Q_OBJECT
    QML_UNCREATABLE("MSPeakListModel is owned by MSFacade")
    Q_PROPERTY(int totalPeakCount READ totalPeakCount NOTIFY modelUpdated)
    Q_PROPERTY(int filteredPeakCount READ filteredPeakCount NOTIFY modelUpdated)

public:
    enum Roles {
        PeakIdRole = Qt::UserRole + 1,
        MzRole,
        IntensityRole,
        RelIntensityRole
    };

    explicit MSPeakListModel(QObject* parent = nullptr);

    int rowCount(const QModelIndex& parent = QModelIndex()) const override;
    QVariant data(const QModelIndex& index, int role = Qt::DisplayRole) const override;
    QHash<int, QByteArray> roleNames() const override;

    void setSpectrum(std::shared_ptr<const ms::MSSpectrum> spectrum);
    void setFilterAndSort(double minRelIntensityPct, bool sortByIntensityDesc, const QString& mzFilterText);

    int totalPeakCount() const;
    int filteredPeakCount() const { return static_cast<int>(m_filteredIndices.size()); }

    Q_INVOKABLE int rowForPeakId(qint64 peakId) const;
    Q_INVOKABLE QVariantMap peakAtRow(int row) const;

signals:
    void modelUpdated();

private:
    void rebuildView();

    std::shared_ptr<const ms::MSSpectrum> m_spectrum;
    double m_maxIntensity = 1.0;
    double m_minRelIntensityPct = 0.0;
    bool m_sortByIntensityDesc = false;
    QString m_mzFilterText;
    std::vector<size_t> m_filteredIndices;
};

class MSFacade : public QObject {
    Q_OBJECT
    QML_UNCREATABLE("MSFacade is owned per-document by V8Process")

    Q_PROPERTY(bool hasExperiment READ hasExperiment NOTIFY experimentChanged)
    Q_PROPERTY(bool busy READ busy NOTIFY busyChanged)
    Q_PROPERTY(QString statusMessage READ statusMessage NOTIFY statusChanged)
    Q_PROPERTY(QString lastError READ lastError NOTIFY statusChanged)
    Q_PROPERTY(QStringList warnings READ warnings NOTIFY statusChanged)
    Q_PROPERTY(QVariantMap experimentSummary READ experimentSummary NOTIFY experimentChanged)
    Q_PROPERTY(QVariantList scanList READ scanList NOTIFY experimentChanged)
    Q_PROPERTY(int activeScanIndex READ activeScanIndex WRITE setActiveScanIndex NOTIFY activeScanChanged)
    Q_PROPERTY(QVariantMap activeScanSummary READ activeScanSummary NOTIFY activeScanChanged)
    Q_PROPERTY(MSPeakListModel* peakModel READ peakModel CONSTANT)
    Q_PROPERTY(qint64 selectedPeakId READ selectedPeakId WRITE setSelectedPeakId NOTIFY selectedPeakIdChanged)

public:
    explicit MSFacade(QObject* parent = nullptr);
    ~MSFacade() override;

    bool hasExperiment() const { return m_experiment != nullptr && !m_experiment->spectra.empty(); }
    bool busy() const { return m_busy; }
    QString statusMessage() const { return m_statusMessage; }
    QString lastError() const { return m_lastError; }
    QStringList warnings() const { return m_warnings; }
    QVariantMap experimentSummary() const { return m_experimentSummary; }
    QVariantList scanList() const { return m_scanList; }
    int activeScanIndex() const { return m_activeScanIndex; }
    void setActiveScanIndex(int idx);
    QVariantMap activeScanSummary() const { return m_activeScanSummary; }
    MSPeakListModel* peakModel() const { return m_peakModel; }
    qint64 selectedPeakId() const { return m_selectedPeakId; }
    void setSelectedPeakId(qint64 peakId);

    const ms::MSExperiment* experiment() const { return m_experiment.get(); }
    void setExperimentDirect(ms::MSExperiment experiment, const QStringList& importWarnings = {});

    Q_INVOKABLE void importFromUrl(const QUrl& fileUrl);
    Q_INVOKABLE void exportMzmlToUrl(const QUrl& fileUrl,
                                     bool zlibCompress = true,
                                     bool use64BitMz = true,
                                     bool indexed = true);
    Q_INVOKABLE void cancelActiveJob();
    Q_INVOKABLE void clearExperiment();
    Q_INVOKABLE void attachPlotItem(SpectrumPlotItem* plotItem);
    Q_INVOKABLE void setPeakFilter(double minRelIntensityPct,
                                   bool sortByIntensityDesc,
                                   const QString& mzFilterText = {});

signals:
    void experimentChanged();
    void activeScanChanged();
    void busyChanged();
    void statusChanged();
    void selectedPeakIdChanged();
    void importFinished(bool ok, const QString& message);
    void exportFinished(bool ok, const QString& message, const QStringList& metadataLossWarnings);

private:
    void rebuildPresentationModels();
    void syncActiveScan();

    std::shared_ptr<ms::MSExperiment> m_experiment;
    std::shared_ptr<const ms::MSSpectrum> m_activeSpectrumPtr;
    MSPeakListModel* m_peakModel = nullptr;
    QPointer<SpectrumPlotItem> m_plotItem;

    QVariantMap m_experimentSummary;
    QVariantList m_scanList;
    int m_activeScanIndex = -1;
    QVariantMap m_activeScanSummary;
    qint64 m_selectedPeakId = -1;

    bool m_busy = false;
    QString m_statusMessage;
    QString m_lastError;
    QStringList m_warnings;

    uint64_t m_jobGeneration = 0;
    std::shared_ptr<std::atomic<bool>> m_activeCancelToken;
};
