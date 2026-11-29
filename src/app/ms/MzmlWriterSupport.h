#pragma once

#include "MSTypes.h"
#include <QString>

class QXmlStreamWriter;

namespace ms {
namespace mzml_writer_detail {

void writeCvParam(QXmlStreamWriter& writer,
                  const QString& accession,
                  const QString& name,
                  const QString& value = {},
                  const QString& unitCvRef = {},
                  const QString& unitAccession = {},
                  const QString& unitName = {});

QString activationAccessionForMethod(const MSPrecursorInfo& precursor,
                                     QString& resolvedName);

} // namespace mzml_writer_detail
} // namespace ms
