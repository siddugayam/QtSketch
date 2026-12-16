// src/app/molecule/SdfBatch.cpp
#include "SdfBatch.h"
#include "../IndigoLoad.h"
#include "EditableMolecule.h"
#include "RenderPrimitives.h"
#include "indigo.h"
#include <algorithm>
#include <QRegularExpression>

SdfBatch::SdfBatch() {
    m_session = indigoAllocSessionId();
}

SdfBatch::~SdfBatch() {
    indigoReleaseSessionId(m_session);
}

void SdfBatch::activateSession() const {
    indigoSetSessionId(m_session);
}

static SdfBatch::Thumbnail buildThumbnail(const QString& molfileText) {
    SdfBatch::Thumbnail thumb;
    EditableMolecule mol(molfileText);
    if (!mol.isValid()) return thumb;
    RenderPrimitives rp = RenderPrimitiveBuilder::build(mol, /*showExplicitH=*/false);
    if (!rp.bbox.valid) return thumb;

    double w = rp.bbox.maxX - rp.bbox.minX; if (w == 0.0) w = 1.0;
    double h = rp.bbox.maxY - rp.bbox.minY; if (h == 0.0) h = 1.0;
    const double pad = 0.1;
    double scale = (1.0 - 2.0 * pad) / std::max(w, h);
    double offX = pad + (1.0 - 2.0 * pad - w * scale) / 2.0;
    double offY = pad + (1.0 - 2.0 * pad - h * scale) / 2.0;

    QHash<AtomId, QPointF> normalizedPos;
    for (const AtomPrim& a : rp.atoms) {
        double nx = offX + (a.x - rp.bbox.minX) * scale;
        double ny = offY + (a.y - rp.bbox.minY) * scale;
        normalizedPos.insert(a.id, QPointF(nx, ny));
        thumb.atoms.append(SdfBatch::ThumbnailAtom{nx, ny, a.element});
    }
    for (const BondPrim& b : rp.bonds) {
        if (!normalizedPos.contains(b.begin) || !normalizedPos.contains(b.end)) continue;
        QPointF p1 = normalizedPos.value(b.begin);
        QPointF p2 = normalizedPos.value(b.end);
        thumb.bonds.append(SdfBatch::ThumbnailBond{p1.x(), p1.y(), p2.x(), p2.y(), b.type});
    }
    return thumb;
}

SdfBatch::BatchRecord SdfBatch::ingestFromHandle(int handle, int indexForLabel, int propsHandle, bool computeThumbnail) const {
    BatchRecord rec;
    const char* mf = indigoMolfile(handle);
    rec.molfileText = mf ? QString::fromUtf8(mf) : QString();

    const char* name = indigoName(handle);
    QString qname = name ? QString::fromUtf8(name).trimmed() : QString();
    rec.label = !qname.isEmpty() ? qname : (QStringLiteral("Record ") + QString::number(indexForLabel + 1));

    if (propsHandle >= 0) {
        int propIter = indigoIterateProperties(propsHandle);
        if (propIter >= 0) {
            int prop;
            while ((prop = indigoNext(propIter)) > 0) {
                const char* key = indigoName(prop);
                if (key) {
                    const QString name = QString::fromUtf8(key);
                    const char* val = indigoGetProperty(propsHandle, name.toUtf8().constData());
                    rec.props.append({name, val ? QString::fromUtf8(val) : QString()});
                }
                indigoFree(prop);
            }
            indigoFree(propIter);
        }
    }

    if (computeThumbnail) {
        rec.thumbnail = buildThumbnail(rec.molfileText);
    }

    return rec;
}

// RDF, CML and CDX files can hold reactions. A reaction record keeps its reaction file text,
// so it opens as a reaction; its thumbnail shows all of its molecules side by side.
std::optional<SdfBatch::BatchRecord> SdfBatch::ingestReactionText(const QString& text, int indexForLabel, bool computeThumbnail) const {
    activateSession();
    const int reaction = loadReactionTolerant(text.toUtf8().constData());
    if (reaction < 0) return std::nullopt;
    // A reaction without molecules cannot be opened, so it is not listed.
    if (indigoCountReactants(reaction) + indigoCountProducts(reaction) <= 0) { indigoFree(reaction); return std::nullopt; }
    BatchRecord rec;
    rec.molfileText = text;
    const char* name = indigoName(reaction);
    const QString qname = name ? QString::fromUtf8(name).trimmed() : QString();
    rec.label = !qname.isEmpty() ? qname : (QStringLiteral("Reaction ") + QString::number(indexForLabel + 1));
    QString merged;
    if (computeThumbnail) {
        const int all = indigoCreateMolecule();
        const int parts = indigoIterateMolecules(reaction);
        int part;
        while (all >= 0 && parts >= 0 && (part = indigoNext(parts)) > 0) {
            const int mapping = indigoMerge(all, part);
            if (mapping >= 0) indigoFree(mapping);
            indigoFree(part);
        }
        if (parts >= 0) indigoFree(parts);
        if (all >= 0) {
            const char* mf = indigoMolfile(all);
            if (mf) merged = QString::fromUtf8(mf);
            indigoFree(all);
        }
    }
    indigoFree(reaction);
    // buildThumbnail may leave another session active (see ingestFromText).
    if (!merged.isEmpty()) rec.thumbnail = buildThumbnail(merged);
    activateSession();
    return rec;
}

std::optional<SdfBatch::BatchRecord> SdfBatch::ingestFromText(const QString& text, int indexForLabel, bool computeThumbnail) const {
    if (text.trimmed().startsWith(QLatin1String("$RXN"))) return ingestReactionText(text, indexForLabel, computeThumbnail);
    activateSession();
    int handle = loadMoleculeTolerant(text.toUtf8().constData());
    if (handle < 0) return std::nullopt;
    BatchRecord rec = ingestFromHandle(handle, indexForLabel, /*propsHandle=*/-1, computeThumbnail);
    // ingestFromHandle's thumbnail step may have silently stolen the active session (see
    // loadFromSdfText's loop comment for the full explanation) -- re-activate before freeing
    // `handle`, which belongs to m_session, not whatever session is active now.
    activateSession();
    indigoFree(handle);
    return rec;
}

bool SdfBatch::loadFromMolfileList(const QStringList& molfiles) {
    if (molfiles.isEmpty()) return false;
    activateSession();

    QList<BatchRecord> parsed;
    int index = 0, skipped = 0;
    QString firstSkipError;
    for (const QString& text : molfiles) {
        std::optional<BatchRecord> rec = ingestFromText(text, index, index < 500);
        if (rec) { parsed.append(*rec); ++index; }
        else if (skipped++ == 0) firstSkipError = QString::fromUtf8(indigoGetLastError());
    }
    m_records = parsed;
    m_skipped = skipped;
    m_firstSkipError = firstSkipError;
    return true;
}

bool SdfBatch::loadFromSdfText(const QString& sdfText) {
    if (sdfText.trimmed().isEmpty()) return false;
    activateSession();

    static const QRegularExpression kGLine(QStringLiteral("^G\\s+\\d+\\s+\\d+\\s*$"),
                                            QRegularExpression::MultilineOption);

    QByteArray utf8 = sdfText.toUtf8();   // must stay alive for the whole loop below --
                                           // indigoReadBuffer does not copy the buffer
    int reader = indigoReadBuffer(utf8.constData(), utf8.size());
    if (reader < 0) return false;
    int iter = indigoIterateSDF(reader);
    if (iter < 0) { indigoFree(reader); return false; }

    QList<BatchRecord> parsed;
    int index = 0, skipped = 0;
    QString firstSkipError;
    int item;
    while ((item = indigoNext(iter)) > 0) {
        int molHandle = item;
        bool ownsFallbackHandle = false;
        if (indigoCountAtoms(item) < 0) {
            const char* raw = indigoRawData(item);
            QString text = raw ? QString::fromUtf8(raw) : QString();
            text.remove(kGLine);
            molHandle = text.isEmpty() ? -1 : loadMoleculeTolerant(text.toUtf8().constData());
            ownsFallbackHandle = true;
        }
        if (molHandle >= 0) {
            parsed.append(ingestFromHandle(molHandle, index, /*propsHandle=*/item, index < 500));
            ++index;
            // ingestFromHandle's thumbnail step constructs a transient EditableMolecule, whose
            // constructor allocates and activates ITS OWN Indigo session -- silently stealing the
            // active session away from this loop's `reader`/`iter` (which belong to m_session).
            // Re-activate before touching `item`/`iter`/`reader` again, or the next indigoNext(iter)
            // call operates under the wrong (or no) session. Confirmed by direct probe: without
            // this, only the first record's thumbnail computation succeeds and subsequent records
            // are silently lost.
            activateSession();
        } else if (skipped++ == 0) {
            firstSkipError = QString::fromUtf8(indigoGetLastError());
        }
        if (ownsFallbackHandle && molHandle >= 0) indigoFree(molHandle);
        indigoFree(item);
    }
    indigoFree(iter);
    indigoFree(reader);

    m_records = parsed;
    m_skipped = skipped;
    m_firstSkipError = firstSkipError;
    return true;
}

bool SdfBatch::realign(const QStringList& alignedMolfiles) {
    if (alignedMolfiles.size() != m_records.size()) return false;
    activateSession();

    QList<BatchRecord> result;
    for (int i = 0; i < alignedMolfiles.size(); ++i) {
        std::optional<BatchRecord> rec = ingestFromText(alignedMolfiles.at(i), i, i < 500);
        if (rec) {
            rec->props = m_records.at(i).props;
            if (rec->label == (QStringLiteral("Record ") + QString::number(i + 1)) && !m_records.at(i).label.isEmpty()) {
                rec->label = m_records.at(i).label;
            }
            result.append(*rec);
        } else {
            result.append(m_records.at(i));
        }
    }
    m_records = result;
    return true;
}

int SdfBatch::recordCount() const { return m_records.size(); }

QString SdfBatch::molfileAt(int index) const {
    if (index < 0 || index >= m_records.size()) return QString();
    return m_records.at(index).molfileText;
}

QString SdfBatch::labelAt(int index) const {
    if (index < 0 || index >= m_records.size()) return QString();
    return m_records.at(index).label;
}

SdfFields SdfBatch::fieldsAt(int index) const {
    if (index < 0 || index >= m_records.size()) return {};
    return m_records.at(index).props;
}

QHash<QString, QString> SdfBatch::propsAt(int index) const {
    QHash<QString, QString> result;
    for (const auto& field : fieldsAt(index)) result.insert(field.first, field.second);
    return result;
}

SdfBatch::WorkingSet SdfBatch::workingSet(int limit) const {
    WorkingSet set;
    for (const BatchRecord& record : m_records) {
        if (record.molfileText.isEmpty()) continue;
        if (record.molfileText.trimmed().startsWith(QLatin1String("$RXN"))) { ++set.reactions; continue; }
        if (limit > 0 && set.molfiles.size() >= limit) { ++set.overLimit; continue; }
        set.molfiles.append(record.molfileText);
        set.labels.append(record.label);
    }
    return set;
}

QString SdfBatch::WorkingSet::note() const {
    QStringList parts;
    if (overLimit > 0)
        parts << QStringLiteral("Only the first %1 of %2 molecules were used.").arg(molfiles.size()).arg(molfiles.size() + overLimit);
    if (reactions > 0)
        parts << (reactions == 1 ? QStringLiteral("1 reaction record was left out.")
                                 : QStringLiteral("%1 reaction records were left out.").arg(reactions));
    return parts.join(QLatin1Char(' '));
}

SdfBatch::Thumbnail SdfBatch::thumbnailAt(int index) const {
    if (index < 0 || index >= m_records.size()) return {};
    return m_records.at(index).thumbnail;
}
