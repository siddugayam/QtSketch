#ifndef FILEIO_H
#define FILEIO_H

#include <QObject>
#include <QFile>
#include <QSaveFile>
#include <QTextStream>
#include <QUrl>
#include <QDebug>
#include <QFileInfo>
#include <QDir>
#include <QBuffer>
#include <QImageReader>
#include <QStandardPaths>
#include <QtQml/qqml.h>

class FileIO : public QObject {
    Q_OBJECT
    QML_ELEMENT
public:
    static QString resolvePath(const QString& fileUrl) {
        const QUrl url(fileUrl);
        return url.isLocalFile() ? url.toLocalFile() : fileUrl;
    }

    static QString resolveUrl(const QUrl& fileUrl) {
        return fileUrl.isLocalFile() ? fileUrl.toLocalFile() : fileUrl.toString();
    }

    Q_INVOKABLE bool write(const QString& fileUrl, const QString& data) {
        const QString path = resolvePath(fileUrl);
        if (path.isEmpty()) return false;
        QSaveFile file(path);
        if (!file.open(QIODevice::WriteOnly)) {
            qWarning() << "FileIO write failed:" << file.errorString();
            return false;
        }
        const QByteArray bytes = data.toUtf8();
        const qint64 written = file.write(bytes);
        bool ok = (written == bytes.size()) && (file.error() == QFile::NoError);
        if (ok) ok = file.commit();
        if (!ok) {
            qWarning() << "FileIO write failed:" << file.errorString();
        }
        return ok;
    }

    Q_INVOKABLE QString read(const QString& fileUrl) {
        const QString path = resolvePath(fileUrl);
        const QFileInfo info(path);
        if (!info.exists() || !info.isFile()) return QString();
        constexpr qint64 kMaxFileSize = 50 * 1024 * 1024; // 50 MB bound (CWE-120)
        if (info.size() > kMaxFileSize) {
            qWarning() << "FileIO read failed: file exceeds maximum allowed size:" << info.size();
            return QString();
        }
        QFile file(path);
        if (!file.open(QIODevice::ReadOnly)) {
            qWarning() << "FileIO read failed:" << file.errorString();
            return QString();
        }
        const QByteArray raw = file.read(kMaxFileSize + 1);
        if (raw.size() > kMaxFileSize) {
            qWarning() << "FileIO read failed: stream exceeded maximum allowed size";
            return QString();
        }
        QString text = QString::fromUtf8(raw);
        text.replace(QStringLiteral("\r\n"), QStringLiteral("\n"));
        return text;
    }

    Q_INVOKABLE bool exists(const QString& fileUrl) {
        return QFile::exists(resolvePath(fileUrl));
    }

    Q_INVOKABLE bool remove(const QString& fileUrl) {
        const QString path = resolvePath(fileUrl);
        const QString rawAppData = QStandardPaths::writableLocation(QStandardPaths::AppDataLocation);
        if (rawAppData.isEmpty() || path.isEmpty()) return false;

        // Every existing call site (MainWindow.qml/MessageDialogs.qml) only ever
        // deletes recovery/autosave files under this app's own AppDataLocation
        // tree. Canonicalize parent directories to handle symlinks (/var vs
        // /private/var on macOS) and prevent symlink escapes outside AppData.
        const QString canonApp = QFileInfo(rawAppData).canonicalFilePath();
        const QString appBase = QDir::cleanPath(canonApp.isEmpty() ? rawAppData : canonApp);
        const QFileInfo targetInfo(path);
        const QString canonDir = QFileInfo(targetInfo.dir().absolutePath()).canonicalFilePath();
        const QString targetDir = QDir::cleanPath(canonDir.isEmpty() ? targetInfo.dir().absolutePath() : canonDir);
        const QString cleanPath = QDir::cleanPath(targetDir + QLatin1Char('/') + targetInfo.fileName());
#ifdef Q_OS_WIN
        const Qt::CaseSensitivity cs = Qt::CaseInsensitive;
#else
        const Qt::CaseSensitivity cs = Qt::CaseSensitive;
#endif
        if (appBase.isEmpty() || !cleanPath.startsWith(appBase + QLatin1Char('/'), cs)) {
            qWarning() << "FileIO remove refused (outside app data directory):" << cleanPath;
            return false;
        }
        return QFile::remove(path);
    }

    Q_INVOKABLE bool mkpath(const QString& dirUrl) {
        return QDir().mkpath(resolvePath(dirUrl));
    }

    Q_INVOKABLE QStringList listFiles(const QString& dirUrl, const QString& filter) {
        QDir dir(resolvePath(dirUrl));
        return dir.entryList(QStringList() << filter, QDir::Files);
    }

    Q_INVOKABLE QString readImageAsDataUri(const QUrl &fileUrl) {
        const QString path = resolveUrl(fileUrl);
        const QFileInfo info(path);
        constexpr qint64 kMaxImageBytes = 5 * 1024 * 1024;
        if (!info.exists() || !info.isFile() || info.size() <= 0 || info.size() > kMaxImageBytes) {
            return QString();
        }
        const QString suffix = info.suffix().toLower();
        QString mimeType;
        if (suffix == QLatin1String("png")) mimeType = QStringLiteral("image/png");
        else if (suffix == QLatin1String("jpg") || suffix == QLatin1String("jpeg")) mimeType = QStringLiteral("image/jpeg");
        else if (suffix == QLatin1String("gif")) mimeType = QStringLiteral("image/gif");
        else if (suffix == QLatin1String("bmp")) mimeType = QStringLiteral("image/bmp");
        else return QString();

        QFile file(path);
        if (!file.open(QIODevice::ReadOnly)) return QString();
        QByteArray bytes = file.read(kMaxImageBytes + 1);
        if (bytes.isEmpty() || bytes.size() > kMaxImageBytes) return QString();
        QBuffer buf(&bytes);
        buf.open(QIODevice::ReadOnly);
        QImageReader reader(&buf);
        if (!reader.canRead()) return QString();

        return QStringLiteral("data:") + mimeType + QStringLiteral(";base64,") + QString::fromLatin1(bytes.toBase64());
    }
};

#endif // FILEIO_H
