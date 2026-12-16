// src/app/molecule/SettingsService.cpp
#include "SettingsService.h"
#include "DocumentManager.h"
#include <QFile>
#include <QSaveFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonArray>
#include <QStandardPaths>
#include <QFontDatabase>
#include <QDebug>
#include <QDir>
#include <cmath>

SettingsService::SettingsService(QObject* parent) : QObject(parent) {
    // Load presets from storage
    loadPresetsFromStorage();
    
    // Initialize with defaults
    m_draftDrawingStyle = DrawingStyle::defaults();
    m_draftPageSettings = PageSettings::defaults();
    m_originalDrawingStyle = m_draftDrawingStyle;
    m_originalPageSettings = m_draftPageSettings;
}

SettingsService::~SettingsService() {
    if (m_presetsDirty) {
        savePresetsToStorage();
    }
}

void SettingsService::initializeDraft(const DrawingStyle& style, const PageSettings& pageSettings) {
    m_originalDrawingStyle = style;
    m_originalPageSettings = pageSettings;
    m_draftDrawingStyle = style;
    m_draftPageSettings = pageSettings;
    emit draftChanged();
}

void SettingsService::initializeDraftFromJson(const QJsonObject& style, const QJsonObject& pageSettings) {
    DrawingStyle ds = DrawingStyle::defaults();
    if (style.contains("bondLength")) {
        const double v = style["bondLength"].toDouble();
        if (std::isfinite(v) && v > 0.0) ds.bondLength = v;
    }
    if (style.contains("lineWidth")) {
        const double v = style["lineWidth"].toDouble();
        if (std::isfinite(v) && v > 0.0) ds.lineWidth = v;
    }
    if (style.contains("fontFamily") && !style["fontFamily"].toString().trimmed().isEmpty()) {
        ds.fontFamily = style["fontFamily"].toString();
    }
    if (style.contains("fontSize")) {
        const int v = style["fontSize"].toInt();
        if (v > 0) ds.fontSize = v;
    }
    if (style.contains("monochrome")) ds.monochrome = style["monochrome"].toBool();
    if (style.contains("modelToMmScale")) {
        const double v = style["modelToMmScale"].toDouble();
        if (std::isfinite(v) && v > 0.0) ds.modelToMmScale = v;
    }

    PageSettings ps = PageSettings::defaults();
    if (pageSettings.contains("widthMm")) {
        const double v = pageSettings["widthMm"].toDouble();
        if (std::isfinite(v) && v > 0.0) ps.widthMm = v;
    }
    if (pageSettings.contains("heightMm")) {
        const double v = pageSettings["heightMm"].toDouble();
        if (std::isfinite(v) && v > 0.0) ps.heightMm = v;
    }
    const auto readMargin = [&](const char* key, double& dst) {
        if (pageSettings.contains(QLatin1StringView(key))) {
            const double v = pageSettings[QLatin1StringView(key)].toDouble();
            if (std::isfinite(v) && v >= 0.0) dst = v;
        }
    };
    readMargin("marginLeftMm", ps.marginLeftMm);
    readMargin("marginRightMm", ps.marginRightMm);
    readMargin("marginTopMm", ps.marginTopMm);
    readMargin("marginBottomMm", ps.marginBottomMm);

    initializeDraft(ds, ps);
}

// Setters with emit
void SettingsService::setDraftBondLength(double value) {
    if (!std::isfinite(value) || value <= 0.0) return;
    if (m_draftDrawingStyle.bondLength != value) {
        m_draftDrawingStyle.bondLength = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftLineWidth(double value) {
    if (!std::isfinite(value) || value <= 0.0) return;
    if (m_draftDrawingStyle.lineWidth != value) {
        m_draftDrawingStyle.lineWidth = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftFontFamily(const QString& value) {
    if (value.trimmed().isEmpty()) return;
    if (m_draftDrawingStyle.fontFamily != value) {
        m_draftDrawingStyle.fontFamily = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftFontSize(int value) {
    if (value <= 0) return;
    if (m_draftDrawingStyle.fontSize != value) {
        m_draftDrawingStyle.fontSize = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftMonochrome(bool value) {
    if (m_draftDrawingStyle.monochrome != value) {
        m_draftDrawingStyle.monochrome = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftPageWidth(double value) {
    if (!std::isfinite(value) || value <= 0.0) return;
    if (m_draftPageSettings.widthMm != value) {
        m_draftPageSettings.widthMm = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftPageHeight(double value) {
    if (!std::isfinite(value) || value <= 0.0) return;
    if (m_draftPageSettings.heightMm != value) {
        m_draftPageSettings.heightMm = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftMarginLeft(double value) {
    if (!std::isfinite(value) || value < 0.0) return;
    if (m_draftPageSettings.marginLeftMm != value) {
        m_draftPageSettings.marginLeftMm = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftMarginRight(double value) {
    if (!std::isfinite(value) || value < 0.0) return;
    if (m_draftPageSettings.marginRightMm != value) {
        m_draftPageSettings.marginRightMm = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftMarginTop(double value) {
    if (!std::isfinite(value) || value < 0.0) return;
    if (m_draftPageSettings.marginTopMm != value) {
        m_draftPageSettings.marginTopMm = value;
        emit draftChanged();
    }
}

void SettingsService::setDraftMarginBottom(double value) {
    if (!std::isfinite(value) || value < 0.0) return;
    if (m_draftPageSettings.marginBottomMm != value) {
        m_draftPageSettings.marginBottomMm = value;
        emit draftChanged();
    }
}

DrawingStyle SettingsService::getDraftDrawingStyle() const {
    return m_draftDrawingStyle;
}

PageSettings SettingsService::getDraftPageSettings() const {
    return m_draftPageSettings;
}

QJsonObject SettingsService::getDraftDrawingStyleJson() const {
    QJsonObject obj;
    obj["bondLength"] = m_draftDrawingStyle.bondLength;
    obj["lineWidth"] = m_draftDrawingStyle.lineWidth;
    obj["fontFamily"] = m_draftDrawingStyle.fontFamily;
    obj["fontSize"] = m_draftDrawingStyle.fontSize;
    obj["monochrome"] = m_draftDrawingStyle.monochrome;
    obj["modelToMmScale"] = m_draftDrawingStyle.modelToMmScale;
    return obj;
}

QJsonObject SettingsService::getDraftPageSettingsJson() const {
    QJsonObject obj;
    obj["widthMm"] = m_draftPageSettings.widthMm;
    obj["heightMm"] = m_draftPageSettings.heightMm;
    obj["marginLeftMm"] = m_draftPageSettings.marginLeftMm;
    obj["marginRightMm"] = m_draftPageSettings.marginRightMm;
    obj["marginTopMm"] = m_draftPageSettings.marginTopMm;
    obj["marginBottomMm"] = m_draftPageSettings.marginBottomMm;
    return obj;
}

QVariantList SettingsService::getPresets() const {
    QVariantList result;
    for (const StylePreset& preset : m_presets) {
        QVariantMap map;
        map["name"] = preset.name;
        map["isBuiltIn"] = preset.isBuiltIn;
        map["bondLength"] = preset.drawingStyle.bondLength;
        map["lineWidth"] = preset.drawingStyle.lineWidth;
        map["fontFamily"] = preset.drawingStyle.fontFamily;
        map["fontSize"] = preset.drawingStyle.fontSize;
        map["monochrome"] = preset.drawingStyle.monochrome;
        map["pageWidth"] = preset.pageSettings.widthMm;
        map["pageHeight"] = preset.pageSettings.heightMm;
        map["marginLeft"] = preset.pageSettings.marginLeftMm;
        map["marginRight"] = preset.pageSettings.marginRightMm;
        map["marginTop"] = preset.pageSettings.marginTopMm;
        map["marginBottom"] = preset.pageSettings.marginBottomMm;
        result.append(map);
    }
    return result;
}

bool SettingsService::loadPreset(int index) {
    if (index < 0 || index >= m_presets.size()) {
        return false;
    }
    
    const StylePreset& preset = m_presets[index];
    m_draftDrawingStyle = preset.drawingStyle;
    m_draftDrawingStyle.modelToMmScale = m_originalDrawingStyle.modelToMmScale;
    m_draftPageSettings = preset.pageSettings;
    emit draftChanged();
    return true;
}

bool SettingsService::savePreset(const QString& name, bool allowOverwrite) {
    const QString trimmed = name.trimmed();
    if (trimmed.isEmpty()) {
        return false;
    }
    
    // Check if preset with this name already exists
    for (int i = 0; i < m_presets.size(); ++i) {
        if (m_presets[i].name.compare(trimmed, Qt::CaseInsensitive) == 0) {
            if (m_presets[i].isBuiltIn) {
                emit presetError(QStringLiteral("Cannot overwrite built-in preset '%1'").arg(m_presets[i].name));
                return false;
            }
            if (!allowOverwrite) {
                emit presetOverwritePrompt(m_presets[i].name);
                return false;
            }
            // Update existing preset
            m_presets[i].drawingStyle = m_draftDrawingStyle;
            m_presets[i].pageSettings = m_draftPageSettings;
            m_presetsDirty = !savePresetsToStorage();
            if (m_presetsDirty) emit presetError(QStringLiteral("Could not save preset '%1' to disk").arg(trimmed));
            emit presetsChanged();
            return !m_presetsDirty;
        }
    }
    
    // Add new preset
    StylePreset preset;
    preset.name = trimmed;
    preset.isBuiltIn = false;
    preset.drawingStyle = m_draftDrawingStyle;
    preset.pageSettings = m_draftPageSettings;
    m_presets.append(preset);
    // On a failed write the preset stays in memory and m_presetsDirty stays true, so the
    // destructor retries; the caller is told it was not saved.
    m_presetsDirty = !savePresetsToStorage();
    if (m_presetsDirty) emit presetError(QStringLiteral("Could not save preset '%1' to disk").arg(trimmed));
    emit presetsChanged();
    return !m_presetsDirty;
}

bool SettingsService::deletePreset(int index) {
    if (index < 0 || index >= m_presets.size()) {
        return false;
    }
    if (m_presets[index].isBuiltIn) {
        emit presetError(QStringLiteral("Cannot delete built-in preset '%1'").arg(m_presets[index].name));
        return false;
    }
    
    m_presets.removeAt(index);
    m_presetsDirty = !savePresetsToStorage();
    if (m_presetsDirty) emit presetError(QStringLiteral("Could not save the preset list to disk"));
    emit presetsChanged();
    return !m_presetsDirty;
}

bool SettingsService::hasPreset(const QString& name) const {
    const QString trimmed = name.trimmed();
    for (const StylePreset& p : m_presets) {
        if (p.name.compare(trimmed, Qt::CaseInsensitive) == 0) return true;
    }
    return false;
}

bool SettingsService::isBuiltInPreset(int index) const {
    if (index < 0 || index >= m_presets.size()) return false;
    return m_presets[index].isBuiltIn;
}

QStringList SettingsService::getAvailableFonts() const {
    QStringList fonts;
    QFontDatabase db;
    fonts = db.families();
    return fonts;
}

void SettingsService::applyToDocument(int docId) {
    // Get the document's V8Process and apply the draft settings
    // This is called from QML when Apply is clicked
    emit applyRequested(docId);
    
    // Also emit that apply was completed
    // The actual application happens in QML via the signal
}

void SettingsService::cancel() {
    m_draftDrawingStyle = m_originalDrawingStyle;
    m_draftPageSettings = m_originalPageSettings;
    emit draftChanged();
    emit cancelRequested();
}

bool SettingsService::hasChanges() const {
    return m_draftDrawingStyle != m_originalDrawingStyle ||
           m_draftPageSettings != m_originalPageSettings;
}

void SettingsService::resetDraftToDefaults() {
    m_draftDrawingStyle = DrawingStyle::defaults();
    m_draftDrawingStyle.modelToMmScale = m_originalDrawingStyle.modelToMmScale;
    m_draftPageSettings = PageSettings::defaults();
    emit draftChanged();
}

void SettingsService::ensureBuiltInPresets() {
    StylePreset builtins[3];
    builtins[0].name = QStringLiteral("Default");
    builtins[0].isBuiltIn = true;
    builtins[0].drawingStyle = DrawingStyle::defaults();
    builtins[0].pageSettings = PageSettings::defaults();

    builtins[1].name = QStringLiteral("Publication");
    builtins[1].isBuiltIn = true;
    builtins[1].drawingStyle = DrawingStyle(1.5, 0.6, QStringLiteral("Arial"), 10, true);
    builtins[1].pageSettings = PageSettings(210, 297, 10, 10, 10, 10);

    builtins[2].name = QStringLiteral("Presentation");
    builtins[2].isBuiltIn = true;
    builtins[2].drawingStyle = DrawingStyle(2.0, 1.0, QStringLiteral("Arial"), 14, false);
    builtins[2].drawingStyle.modelToMmScale = 5.08 / 1.5;
    builtins[2].pageSettings = PageSettings(210, 297, 20, 20, 20, 20);

    int insertPos = 0;
    for (const StylePreset& b : builtins) {
        int found = -1;
        for (int i = 0; i < m_presets.size(); ++i) {
            if (m_presets[i].name.compare(b.name, Qt::CaseInsensitive) == 0) {
                found = i;
                break;
            }
        }
        if (found >= 0) {
            m_presets[found].isBuiltIn = true;
        } else {
            m_presets.insert(insertPos, b);
        }
        ++insertPos;
    }
}

QString SettingsService::getPresetsPath() const {
    QString appData = QStandardPaths::writableLocation(QStandardPaths::AppDataLocation);
    return appData + "/presets/drawing_style_presets.json";
}

void SettingsService::loadPresetsFromStorage() {
    if (m_presetsLoaded) return;
    
    QString path = getPresetsPath();
    QFile file(path);
    
    if (!file.open(QIODevice::ReadOnly)) {
        ensureBuiltInPresets();
        m_presetsLoaded = true;
        return;
    }
    
    QByteArray data = file.readAll();
    file.close();
    
    QJsonDocument doc = QJsonDocument::fromJson(data);
    if (!doc.isArray()) {
        qWarning() << "SettingsService: Invalid presets format, using defaults";
        // keep a copy; the next save overwrites this file
        QFile::remove(path + ".corrupt");
        QFile::copy(path, path + ".corrupt");
        ensureBuiltInPresets();
        m_presetsDirty = true;
        m_presetsLoaded = true;
        return;
    }
    
    QJsonArray array = doc.array();
    for (const QJsonValue& value : array) {
        if (value.isObject()) {
            QJsonObject obj = value.toObject();
            StylePreset preset;
            preset.name = obj["name"].toString().trimmed();
            if (preset.name.isEmpty()) continue;
            preset.isBuiltIn = obj.contains("isBuiltIn") ? obj["isBuiltIn"].toBool() :
                               (preset.name.compare(QLatin1String("Default"), Qt::CaseInsensitive) == 0 ||
                                preset.name.compare(QLatin1String("Publication"), Qt::CaseInsensitive) == 0 ||
                                preset.name.compare(QLatin1String("Presentation"), Qt::CaseInsensitive) == 0);
            
            QJsonObject styleObj = obj["drawingStyle"].toObject();
            const double bl = styleObj["bondLength"].toDouble(1.5);
            const double lw = styleObj["lineWidth"].toDouble(0.6);
            const int fs = styleObj["fontSize"].toInt(10);
            const double mms = styleObj["modelToMmScale"].toDouble(5.08 / 1.5);
            preset.drawingStyle.bondLength = (std::isfinite(bl) && bl > 0.0) ? bl : 1.5;
            preset.drawingStyle.lineWidth = (std::isfinite(lw) && lw > 0.0) ? lw : 0.6;
            preset.drawingStyle.fontFamily = styleObj["fontFamily"].toString("Arial");
            if (preset.drawingStyle.fontFamily.trimmed().isEmpty()) preset.drawingStyle.fontFamily = QStringLiteral("Arial");
            preset.drawingStyle.fontSize = (fs > 0) ? fs : 10;
            preset.drawingStyle.monochrome = styleObj["monochrome"].toBool(true);
            preset.drawingStyle.modelToMmScale = (std::isfinite(mms) && mms > 0.0) ? mms : (5.08 / 1.5);
            
            QJsonObject pageObj = obj["pageSettings"].toObject();
            const double pw = pageObj["widthMm"].toDouble(210);
            const double ph = pageObj["heightMm"].toDouble(297);
            const auto validMargin = [&](const char* k) {
                const double v = pageObj[QLatin1StringView(k)].toDouble(0);
                return (std::isfinite(v) && v >= 0.0) ? v : 0.0;
            };
            preset.pageSettings.widthMm = (std::isfinite(pw) && pw > 0.0) ? pw : 210.0;
            preset.pageSettings.heightMm = (std::isfinite(ph) && ph > 0.0) ? ph : 297.0;
            preset.pageSettings.marginLeftMm = validMargin("marginLeftMm");
            preset.pageSettings.marginRightMm = validMargin("marginRightMm");
            preset.pageSettings.marginTopMm = validMargin("marginTopMm");
            preset.pageSettings.marginBottomMm = validMargin("marginBottomMm");
            
            m_presets.append(preset);
        }
    }
    ensureBuiltInPresets();
    m_presetsLoaded = true;
}

bool SettingsService::savePresetsToStorage() {
    if (!m_presetsLoaded) return true;
    
    QString path = getPresetsPath();
    QDir().mkpath(QFileInfo(path).dir().path());
    
    QJsonArray array;
    for (const StylePreset& preset : m_presets) {
        QJsonObject obj;
        obj["name"] = preset.name;
        obj["isBuiltIn"] = preset.isBuiltIn;
        
        QJsonObject styleObj;
        styleObj["bondLength"] = preset.drawingStyle.bondLength;
        styleObj["lineWidth"] = preset.drawingStyle.lineWidth;
        styleObj["fontFamily"] = preset.drawingStyle.fontFamily;
        styleObj["fontSize"] = preset.drawingStyle.fontSize;
        styleObj["monochrome"] = preset.drawingStyle.monochrome;
        styleObj["modelToMmScale"] = preset.drawingStyle.modelToMmScale;
        obj["drawingStyle"] = styleObj;
        
        QJsonObject pageObj;
        pageObj["widthMm"] = preset.pageSettings.widthMm;
        pageObj["heightMm"] = preset.pageSettings.heightMm;
        pageObj["marginLeftMm"] = preset.pageSettings.marginLeftMm;
        pageObj["marginRightMm"] = preset.pageSettings.marginRightMm;
        pageObj["marginTopMm"] = preset.pageSettings.marginTopMm;
        pageObj["marginBottomMm"] = preset.pageSettings.marginBottomMm;
        obj["pageSettings"] = pageObj;
        
        array.append(obj);
    }
    
    QJsonDocument doc(array);
    QSaveFile file(path);
    const QByteArray bytes = doc.toJson();
    if (!(file.open(QIODevice::WriteOnly) && file.write(bytes) == bytes.size() && file.commit())) {
        qWarning() << "SettingsService: Failed to save presets to" << path;
        return false;
    }
    return true;
}
