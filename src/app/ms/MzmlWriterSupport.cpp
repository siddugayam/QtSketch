#include "MzmlWriterSupport.h"

#include <QXmlStreamWriter>

namespace ms {
namespace mzml_writer_detail {

void writeCvParam(QXmlStreamWriter& writer,
                  const QString& accession,
                  const QString& name,
                  const QString& value,
                  const QString& unitCvRef,
                  const QString& unitAccession,
                  const QString& unitName) {
    writer.writeEmptyElement(QStringLiteral("cvParam"));
    writer.writeAttribute(QStringLiteral("cvRef"), QStringLiteral("MS"));
    writer.writeAttribute(QStringLiteral("accession"), accession);
    writer.writeAttribute(QStringLiteral("name"), name);
    writer.writeAttribute(QStringLiteral("value"), value);
    if (!unitAccession.isEmpty()) {
        writer.writeAttribute(QStringLiteral("unitCvRef"),
                              unitCvRef.isEmpty() ? QStringLiteral("UO") : unitCvRef);
        writer.writeAttribute(QStringLiteral("unitAccession"), unitAccession);
        writer.writeAttribute(QStringLiteral("unitName"), unitName);
    }
}

QString activationAccessionForMethod(const MSPrecursorInfo& precursor,
                                     QString& resolvedName) {
    if (!precursor.activationCvAccession.isEmpty()) {
        if (precursor.activationCvAccession == QLatin1String("MS:1000133")) {
            resolvedName = QStringLiteral("collision-induced dissociation");
        } else if (precursor.activationCvAccession == QLatin1String("MS:1000422")) {
            resolvedName = QStringLiteral("beam-type collision-induced dissociation");
        } else if (precursor.activationCvAccession == QLatin1String("MS:1000598")) {
            resolvedName = QStringLiteral("electron transfer dissociation");
        } else if (precursor.activationCvAccession == QLatin1String("MS:1000250")) {
            resolvedName = QStringLiteral("electron capture dissociation");
        } else if (precursor.activationCvAccession == QLatin1String("MS:1000262")) {
            resolvedName = QStringLiteral("infrared multiphoton dissociation");
        } else if (precursor.activationCvAccession == QLatin1String("MS:1000599")) {
            resolvedName = QStringLiteral("pulsed q dissociation");
        } else if (precursor.activationCvAccession == QLatin1String("MS:1000435")) {
            resolvedName = QStringLiteral("photodissociation");
        } else if (precursor.activationCvAccession == QLatin1String("MS:1001880")) {
            resolvedName = QStringLiteral("in-source collision-induced dissociation");
        } else {
            resolvedName = precursor.activationMethod.isEmpty()
                               ? QStringLiteral("dissociation method")
                               : precursor.activationMethod;
        }
        return precursor.activationCvAccession;
    }

    const QString method = precursor.activationMethod.trimmed().toUpper();
    if (method == QLatin1String("CID")) {
        resolvedName = QStringLiteral("collision-induced dissociation");
        return QStringLiteral("MS:1000133");
    }
    if (method == QLatin1String("HCD")) {
        resolvedName = QStringLiteral("beam-type collision-induced dissociation");
        return QStringLiteral("MS:1000422");
    }
    if (method == QLatin1String("ETD")) {
        resolvedName = QStringLiteral("electron transfer dissociation");
        return QStringLiteral("MS:1000598");
    }
    if (method == QLatin1String("ECD")) {
        resolvedName = QStringLiteral("electron capture dissociation");
        return QStringLiteral("MS:1000250");
    }
    if (method == QLatin1String("IRMPD")) {
        resolvedName = QStringLiteral("infrared multiphoton dissociation");
        return QStringLiteral("MS:1000262");
    }
    if (method == QLatin1String("PQD")) {
        resolvedName = QStringLiteral("pulsed q dissociation");
        return QStringLiteral("MS:1000599");
    }
    if (method == QLatin1String("UVPD")) {
        resolvedName = QStringLiteral("photodissociation");
        return QStringLiteral("MS:1000435");
    }
    if (method == QLatin1String("IN-SOURCE CID") || method == QLatin1String("ISCID")) {
        resolvedName = QStringLiteral("in-source collision-induced dissociation");
        return QStringLiteral("MS:1001880");
    }
    return {};
}

} // namespace mzml_writer_detail
} // namespace ms
