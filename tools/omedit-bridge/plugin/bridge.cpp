// sollabbridge: in-process animation bridge for OMEdit 1.28.0-dev-2213 (Windows, MSYS2 UCRT64, Qt 6.11.0).
//
// Loaded as a Qt "generic" plugin (QT_PLUGIN_PATH=<dir>, QT_QPA_GENERIC_PLUGINS=sollabbridge), so OMEdit itself is
// not modified. Serves JSON over HTTP on 127.0.0.1:$SOLLAB_BRIDGE_PORT: POST /api {"op": ..., ...}, GET /status.
//
// Safety model
// - Build pinning: some state lives in non-slot members (TimeManager, camera). Those are reached at pinned addresses
//   and offsets that are valid ONLY for the allow-listed executables below (SHA-256 of the running .exe). On any other
//   build every op fails closed with an error; nothing pinned is ever called.
// - Threading: everything runs on the GUI thread, like OMEdit's own MCP server. The bridge never spins an event loop.
//   Requests are executed strictly one at a time; a request that arrives while an op is running (possible only when
//   OMEdit itself spins events, e.g. the first load of an animation window) is queued.
// - Rebuilds: OMEdit rebuilds the whole scene when it reloads a result (e.g. after resimulate). The bridge notices the
//   destruction of the old scene, and restores time, play state, hidden objects and the case label before the next
//   frame is rendered (deferred to the event loop, never inside OMEdit's own call stack).
//
// Ops: status, state, open, reload, close, control, camera, follow, visibility, layout, frame, label, simulateWithAnimation
// (see README.md).
#include <QGenericPlugin>
#include <QTcpServer>
#include <QTcpSocket>
#include <QApplication>
#include <QWidget>
#include <QMdiArea>
#include <QMdiSubWindow>
#include <QLineEdit>
#include <QComboBox>
#include <QCheckBox>
#include <QAction>
#include <QQuickWidget>
#include <QQuickItem>
#include <QQuickWindow>
#include <QQmlListReference>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QBuffer>
#include <QImage>
#include <QElapsedTimer>
#include <QFile>
#include <QFileInfo>
#include <QDir>
#include <QDateTime>
#include <QTimer>
#include <QPointer>
#include <QVector3D>
#include <QQuaternion>
#include <QCryptographicHash>
#include <QSet>
#include <QHash>
#include <deque>
#include <cmath>
#include <cstring>
#include <windows.h>

namespace {

// ---------------------------------------------------------------------------------------------------------------
// Pinned build (OpenModelica v1.28.0-dev-2213-gc3316fef06, 64-bit). Addresses are virtual addresses at image base
// 0x140000000 (from `nm -C OMEdit.exe`); offsets from disassembly of the accessors noted next to them.
// ---------------------------------------------------------------------------------------------------------------
const char *const kAllowedSha256[] = {
  "f811f2f9752ca4e8ceb7f774ba856d9a3120f2bc861e58f7c99b95eb4437bc3e",  // bin\OMEdit.exe (stock)
  "5a4944f7c1caad789d5a9ad36dbee6e0bd98b2c3dcd8062c67136bd692d102cd",  // bin\OMEdit-smooth.exe (96-sided pipes)
};
constexpr quint64 kImageBase = 0x140000000ULL;
constexpr quint64 VA_openAnimationFile = 0x1404e13d0;  // AbstractAnimationWindow::openAnimationFile(QString)
constexpr quint64 VA_updateSceneTime = 0x1404e6620;    // AbstractAnimationWindow::updateSceneTime(double)
constexpr quint64 VA_getTimeManager = 0x1404ecd00;     // VisualizationAbstract::getTimeManager() const
constexpr quint64 VA_isPaused = 0x140480f90;           // TimeManager::isPaused() const
constexpr quint64 VA_getVisTime = 0x140480f20;         // TimeManager::getVisTime() const
constexpr quint64 VA_getStartTime = 0x140480ee0;       // TimeManager::getStartTime() const
constexpr quint64 VA_getEndTime = 0x140480ec0;         // TimeManager::getEndTime() const
constexpr quint64 VA_getSpeedUp = 0x140481010;         // TimeManager::getSpeedUp()
constexpr quint64 VA_canRepeat = 0x140480fe0;          // TimeManager::canRepeat() const
constexpr quint64 VA_setCameraState = 0x1404ef010;     // Quick3DViewerWidget::setCameraState(CameraState const&)
constexpr quint64 VA_orbitCamera = 0x1404ef040;        // Quick3DViewerWidget::orbitCamera(float, float)
constexpr quint64 VA_panCamera = 0x1404ef350;          // Quick3DViewerWidget::panCamera(float, float)
constexpr quint64 VA_fitToScene = 0x1404eee70;         // Quick3DViewerWidget::fitToScene()
constexpr int OFF_mpVisualization = 0x68;              // AbstractAnimationWindow (playSlotFunction: mov rcx,[rcx+0x68])
constexpr int OFF_camera = 0x70;                       // Quick3DViewerWidget mCenter/mOrientation/mDistance (setCameraState)

struct CameraState { QVector3D center; QQuaternion orientation; float distance; };
static_assert(sizeof(CameraState) == 32, "CameraState layout");
static_assert(offsetof(CameraState, orientation) == 12 && offsetof(CameraState, distance) == 28, "CameraState offsets");

bool gPinned = false;
QString gExeName, gExeSha;
template <typename F> F fn(quint64 va) { return reinterpret_cast<F>(reinterpret_cast<quint8 *>(GetModuleHandleW(nullptr)) + (va - kImageBase)); }

// Typed wrappers (member functions: `this` first, MS x64 / mingw-w64 calling convention).
void *visualization(QWidget *w) { return *reinterpret_cast<void **>(reinterpret_cast<quint8 *>(w) + OFF_mpVisualization); }
void *timeManager(QWidget *w) { void *v = visualization(w); return v ? fn<void *(*)(void *)>(VA_getTimeManager)(v) : nullptr; }
struct Clock { bool ok = false; double t = 0, start = 0, end = 0, speed = 1; bool paused = true, repeat = false; };
Clock clockOf(QWidget *w)
{
  Clock c;
  void *tm = timeManager(w);
  if (!tm) return c;
  c.ok = true;
  c.t = fn<double (*)(void *)>(VA_getVisTime)(tm);
  c.start = fn<double (*)(void *)>(VA_getStartTime)(tm);
  c.end = fn<double (*)(void *)>(VA_getEndTime)(tm);
  c.speed = fn<double (*)(void *)>(VA_getSpeedUp)(tm);
  c.paused = fn<bool (*)(void *)>(VA_isPaused)(tm);
  c.repeat = fn<bool (*)(void *)>(VA_canRepeat)(tm);
  return c;
}
void seekTo(QWidget *w, double t) { fn<void (*)(void *, double)>(VA_updateSceneTime)(w, t); }  // clamps itself
void openFile(QWidget *w, const QString &path) { fn<void (*)(void *, QString)>(VA_openAnimationFile)(w, path); }
CameraState cameraOf(QQuickWidget *q) { CameraState c; std::memcpy(&c, reinterpret_cast<quint8 *>(q) + OFF_camera, sizeof c); return c; }
void setCamera(QQuickWidget *q, const CameraState &c) { fn<void (*)(void *, const CameraState *)>(VA_setCameraState)(q, &c); }

// OMEdit's own result reader (omc_result.dll, loaded by OMEdit itself): a plain C API, so no build pinning is needed.
struct ResultApi {
  void *(*open)(const char *, char **) = nullptr;
  void (*close)(void *) = nullptr;
  int (*has)(const void *, const char *) = nullptr;
  int (*valueAt)(void *, const char *, double, double *) = nullptr;
  bool ok() const { return open && close && has && valueAt; }
};
const ResultApi &resultApi()
{
  static const ResultApi api = [] {
    ResultApi r;
    HMODULE m = GetModuleHandleW(L"omc_result.dll");
    if (!m) m = LoadLibraryW(L"omc_result.dll");
    if (m) {
      r.open = reinterpret_cast<void *(*)(const char *, char **)>(reinterpret_cast<void *>(GetProcAddress(m, "omc_result_open")));
      r.close = reinterpret_cast<void (*)(void *)>(reinterpret_cast<void *>(GetProcAddress(m, "omc_result_close")));
      r.has = reinterpret_cast<int (*)(const void *, const char *)>(reinterpret_cast<void *>(GetProcAddress(m, "omc_result_has_variable")));
      r.valueAt = reinterpret_cast<int (*)(void *, const char *, double, double *)>(reinterpret_cast<void *>(GetProcAddress(m, "omc_result_value_at")));
    }
    return r;
  }();
  return api;
}

QElapsedTimer gClock;
double nowMs() { return double(gClock.nsecsElapsed()) / 1e6; }
void logLine(const QString &s)
{
  const QString path = qEnvironmentVariable("SOLLAB_BRIDGE_LOG");
  if (path.isEmpty()) return;
  QFile f(path);
  if (f.open(QIODevice::Append | QIODevice::Text))
    f.write((QDateTime::currentDateTime().toString(Qt::ISODateWithMs) + " " + s + "\n").toUtf8());
}

// ---------------------------------------------------------------------------------------------------------------
// Window bookkeeping
// ---------------------------------------------------------------------------------------------------------------
struct Win {
  QPointer<QWidget> w;
  QString path;              // full result path, when known (opened/reloaded through the bridge, or told by the client)
  QString label;             // case label shown in the title and reported in every reply
  QSet<QString> hidden;      // visualizer ids hidden through the bridge (re-applied after every rebuild)
  void *vis = nullptr;       // OMEdit's current visualization object; changes on every rebuild
  QPointer<QObject> sentinel;  // a scene node of the current scene; its destruction announces a rebuild
  Clock last;                // last clock seen in a safe context
  double lastAt = 0;
  CameraState cam{};
  bool restore = true;
  int generation = 0;
  QJsonObject lastRebuild;
  bool bridgeReload = false;  // a reload started by the bridge itself restores explicitly
  bool rebuildPending = false;  // the old scene was destroyed (OMEdit is reloading); restore once the new one exists
  struct Follow {               // camera follow: a translating or co-rotating frame attached to a target
    int kind = 0;               // 0 stationary, 1 a scene object (id or prefix), 2 point variables of the shown result
    QString object;
    QStringList variables;      // x, y[, z] in world coordinates (the scene's coordinates)
    QVector3D offset;           // camera centre minus target when the follow started (world), for reporting
    bool rotate = false;        // co-rotate with the object's scene-node rotation
    QString angle;              // or co-rotate by this result variable (rad) about axis (planar bodies: X.phi about z)
    QVector3D axis{0, 0, 1};
    // Absolute attachment: centre = p + q(rRel), orientation = q * qRel (q = 1 when translating); the distance stays the
    // user's. rRel/qRel are recaptured whenever the camera is not what the follow last set (mouse, animation_camera).
    QVector3D rRel;
    QQuaternion qRel;
    bool captured = false;
    QVector3D lastP;            // target pose and camera of the last application
    QQuaternion lastQ;
    CameraState lastCam;
    bool haveLast = false;
    QPointer<QObject> node;     // resolved scene node; re-resolved after every rebuild
    void *reader = nullptr;     // omc_result handle on the shown result; reopened when the result changes
    QString readerPath;
    int readerGeneration = -1;
    QString error;              // why the target cannot be resolved now (e.g. not in the shown result); empty when following
  } follow;
  QPointer<QQuickWindow> hooked;  // the viewer's QQuickWindow whose beforeSynchronizing drives the follow
};
QHash<QWidget *, Win> gWins;

void stopFollow(Win &s)
{
  if (s.follow.reader && resultApi().ok()) resultApi().close(s.follow.reader);
  s.follow = Win::Follow{};
}

QList<QWidget *> animationWindows()
{
  QList<QWidget *> out;
  for (QWidget *w : QApplication::allWidgets())
    if (w->objectName() == QLatin1String("animationWindow") && w->inherits("AbstractAnimationWindow")) out << w;
  return out;
}
QQuickWidget *viewerOf(QWidget *w)
{
  for (QQuickWidget *q : w->findChildren<QQuickWidget *>())
    if (q->inherits("Quick3DViewerWidget")) return q;
  return nullptr;
}
QList<QObject *> sceneNodes(QQuickWidget *q)
{
  QList<QObject *> out;
  QObject *root = q && q->rootObject() ? q->rootObject()->findChild<QObject *>("sceneRoot") : nullptr;
  if (!root) return out;
  QQmlListReference ref(root, "children");
  if (!ref.isValid()) ref = QQmlListReference(root, "data");
  for (qsizetype i = 0; i < ref.count(); ++i)
    if (QObject *o = ref.at(i)) out << o;
  return out;
}
QString fileNameOf(QWidget *w)  // OMEdit titles the window with the result file name
{
  QString t = w->windowTitle();
  const int i = t.indexOf(QStringLiteral("  ·  "));
  return i >= 0 ? t.left(i) : t;
}
void applyTitle(Win &s)
{
  if (!s.w) return;
  const QString base = fileNameOf(s.w);
  s.w->setWindowTitle(s.label.isEmpty() ? base : base + QStringLiteral("  ·  ") + s.label);
}
bool matches(const QString &id, const QString &pattern)
{
  return id == pattern || id.startsWith(pattern + '.') || id.startsWith(pattern + '[');
}
void applyHidden(QQuickWidget *q, const QSet<QString> &hidden)
{
  for (QObject *n : sceneNodes(q)) {
    bool hide = false;
    for (const QString &p : hidden) if (matches(n->objectName(), p)) { hide = true; break; }
    n->setProperty("visible", !hide);
  }
}
QJsonArray v3(const QVector3D &v) { return QJsonArray{v.x(), v.y(), v.z()}; }
QJsonObject cameraJson(QQuickWidget *q)
{
  const CameraState c = cameraOf(q);
  const QVector3D back = c.orientation.rotatedVector(QVector3D(0, 0, 1));
  QJsonObject o;
  o["center"] = v3(c.center);
  o["orientation"] = QJsonArray{c.orientation.scalar(), c.orientation.x(), c.orientation.y(), c.orientation.z()};
  o["distance"] = c.distance;
  o["position"] = v3(c.center + back * c.distance);
  o["viewDirection"] = v3(-back);
  return o;
}

// ---------------------------------------------------------------------------------------------------------------
class Bridge : public QObject
{
public:
  Bridge()
  {
    gClock.start();
    // Identify the running executable; enable pinned access only for allow-listed builds.
    wchar_t buf[MAX_PATH * 4];
    const DWORD n = GetModuleFileNameW(nullptr, buf, DWORD(std::size(buf)));
    const QString exe = QString::fromWCharArray(buf, int(n));
    gExeName = QFileInfo(exe).fileName();
    QFile f(exe);
    if (f.open(QIODevice::ReadOnly)) {
      QCryptographicHash h(QCryptographicHash::Sha256);
      h.addData(&f);
      gExeSha = QString::fromLatin1(h.result().toHex());
    }
    for (const char *s : kAllowedSha256) gPinned = gPinned || gExeSha == QLatin1String(s);
    mServer = new QTcpServer(this);
    const int port = qEnvironmentVariableIntValue("SOLLAB_BRIDGE_PORT");
    const bool ok = mServer->listen(QHostAddress::LocalHost, quint16(port ? port : 3021));
    logLine(QString("sollabbridge pid %1 exe %2 sha %3 pinned=%4 listening=%5 port=%6")
              .arg(QCoreApplication::applicationPid()).arg(gExeName, gExeSha).arg(gPinned).arg(ok).arg(mServer->serverPort()));
    connect(mServer, &QTcpServer::newConnection, this, [this]() {
      while (QTcpSocket *s = mServer->nextPendingConnection()) {
        connect(s, &QTcpSocket::readyRead, this, [this, s]() { onReadyRead(s); });
        connect(s, &QTcpSocket::disconnected, s, &QObject::deleteLater);
        connect(s, &QObject::destroyed, this, [this, s]() { mBuf.remove(s); });  // no stale buffer for a reused address
      }
    });
    auto *poll = new QTimer(this);
    poll->setInterval(20);
    connect(poll, &QTimer::timeout, this, [this]() { if (!mBusy) track(); });
    poll->start();
  }

private:
  QTcpServer *mServer = nullptr;
  QHash<QTcpSocket *, QByteArray> mBuf;
  std::deque<std::pair<QPointer<QTcpSocket>, QByteArray>> mQueue;  // (socket, request body or "GET /status")
  bool mBusy = false;

  // ---- HTTP framing --------------------------------------------------------------------------------------------
  static constexpr qint64 kMaxHeader = 16 * 1024, kMaxBody = 1024 * 1024;
  void onReadyRead(QTcpSocket *s)
  {
    QByteArray &b = mBuf[s];
    b += s->readAll();
    const int he = b.indexOf("\r\n\r\n");
    if (he < 0 ? b.size() > kMaxHeader : he > kMaxHeader) { mBuf.remove(s); reply(s, err("request header too large"), 431); return; }
    if (he < 0) return;
    const QList<QByteArray> lines = b.left(he).split('\n');
    const QList<QByteArray> rq = lines.value(0).trimmed().split(' ');
    qint64 len = 0;
    for (const QByteArray &l : lines) {
      const QByteArray k = l.trimmed().toLower();
      if (k.startsWith("transfer-encoding:")) { mBuf.remove(s); reply(s, err("chunked requests are not supported"), 400); return; }
      if (k.startsWith("content-length:")) {
        bool ok = false;
        len = l.trimmed().mid(15).trimmed().toLongLong(&ok);
        if (!ok || len < 0 || len > kMaxBody) { mBuf.remove(s); reply(s, err("bad or too large Content-Length"), 400); return; }
      }
    }
    if (b.size() < he + 4 + len) return;
    const QByteArray body = b.mid(he + 4, len);
    const QByteArray method = rq.value(0), path = rq.value(1);
    mBuf.remove(s);
    if (method == "GET" && path == "/status") mQueue.emplace_back(s, QByteArray("{\"op\":\"status\"}"));
    else if (method == "POST" && path == "/api") mQueue.emplace_back(s, body);
    else { reply(s, QJsonObject{{"ok", false}, {"error", "use POST /api with a JSON body, or GET /status"}}, 404); return; }
    pump();
  }
  void reply(QTcpSocket *s, const QJsonObject &o, int code = 200)
  {
    if (!s) return;
    const QByteArray body = QJsonDocument(o).toJson(QJsonDocument::Compact);
    s->write("HTTP/1.1 " + QByteArray::number(code) + (code == 200 ? " OK" : " Error") +
             "\r\nContent-Type: application/json\r\nContent-Length: " + QByteArray::number(body.size()) +
             "\r\nConnection: close\r\n\r\n" + body);
    s->disconnectFromHost();
  }
  void pump()
  {
    if (mBusy) return;  // re-entered from an event loop spun inside OMEdit: run after the current op
    while (!mQueue.empty()) {
      auto [s, body] = mQueue.front();
      mQueue.pop_front();
      mBusy = true;
      QJsonObject res;
      const double t0 = nowMs();
      QJsonParseError pe;
      const QJsonDocument d = QJsonDocument::fromJson(body, &pe);
      if (!d.isObject()) res = err(QString("bad JSON: %1").arg(pe.errorString()));
      else res = dispatch(d.object());
      res["elapsed_ms"] = nowMs() - t0;
      mBusy = false;
      reply(s, res);
    }
  }

  // ---- helpers ----------------------------------------------------------------------------------------------------
  static QJsonObject err(const QString &m) { return QJsonObject{{"ok", false}, {"error", m}}; }

  Win &win(QWidget *w)
  {
    Win &s = gWins[w];
    if (!s.w) s.w = w;
    return s;
  }
  // Pick the target window: {"window": index | result path | file name}; default: the active MDI sub-window's
  // animation window, else the only one.
  QWidget *target(const QJsonObject &a, QString *why)
  {
    const QList<QWidget *> ws = animationWindows();
    if (ws.isEmpty()) { *why = "no animation window is open"; return nullptr; }
    const QJsonValue sel = a.value("window");
    if (sel.isDouble()) {
      const int i = sel.toInt();
      if (i >= 0 && i < ws.size()) return ws[i];
      *why = "window index out of range"; return nullptr;
    }
    if (sel.isString()) {
      const QString p = sel.toString();
      for (QWidget *w : ws) {  // 1. exact result path
        const Win &s = win(w);
        if (!s.path.isEmpty() && QFileInfo(s.path) == QFileInfo(p)) return w;
      }
      QWidget *byName = nullptr;  // 2. file name, only among windows whose path the bridge does not know yet
      for (QWidget *w : ws) {
        if (!win(w).path.isEmpty() || fileNameOf(w) != QFileInfo(p).fileName()) continue;
        if (byName) { *why = "several animation windows show a file named " + QFileInfo(p).fileName(); return nullptr; }
        byName = w;
      }
      if (byName) return byName;
      *why = "no animation window shows " + p; return nullptr;
    }
    if (ws.size() == 1) return ws.first();
    for (QWidget *w : ws)
      if (auto *sub = qobject_cast<QMdiSubWindow *>(w->parentWidget()))
        if (sub->mdiArea() && sub->mdiArea()->activeSubWindow() == sub) return w;
    *why = "several animation windows are open: pass \"window\""; return nullptr;
  }

  // Keep a sentinel on the current scene so a rebuild is noticed the moment OMEdit deletes the old scene.
  void arm(Win &s)
  {
    QQuickWidget *q = viewerOf(s.w);
    const QList<QObject *> nodes = sceneNodes(q);
    QObject *first = nodes.value(0);
    if (!first || first == s.sentinel) return;
    s.sentinel = first;
    QPointer<QWidget> w = s.w.data();
    // Pointer comparison alone is not enough: the new visualization can reuse the old one's address.
    connect(first, &QObject::destroyed, this, [this, w]() {
      if (!w) return;
      win(w).rebuildPending = true;
      scheduleRestore(w);
    });
  }
  void scheduleRestore(QPointer<QWidget> w)
  {
    QTimer::singleShot(0, this, [this, w]() {
      if (!w) return;
      if (mBusy) { QTimer::singleShot(20, this, [this, w]() { if (w) scheduleRestore(w); }); return; }  // never inside an op
      afterRebuild(w);
    });
  }

  // ---- camera follow ------------------------------------------------------------------------------------------------
  // The target point in scene (= Modelica world) coordinates, as OMEdit shows it at the current animation time.
  // The shown result, opened through omc_result (point variables and the angle of a co-rotating frame).
  bool followReader(Win &s, QString *why)
  {
    Win::Follow &f = s.follow;
    const ResultApi &api = resultApi();
    if (!api.ok()) { if (why) *why = "omc_result.dll is not available"; return false; }
    if (s.path.isEmpty()) { if (why) *why = "the bridge does not know this window's result file (pass \"path\")"; return false; }
    if (!f.reader || f.readerPath != s.path || f.readerGeneration != s.generation) {
      if (f.reader) api.close(f.reader);
      f.reader = api.open(s.path.toUtf8().constData(), nullptr);
      f.readerPath = s.path;
      f.readerGeneration = s.generation;
      if (!f.reader) { if (why) *why = "cannot read " + s.path; return false; }
    }
    return true;
  }
  bool followValue(Win &s, const QString &name, double *v, QString *why)
  {
    if (!followReader(s, why)) return false;
    if (resultApi().valueAt(s.follow.reader, name.toUtf8().constData(), clockOf(s.w).t, v)) return true;
    if (why) *why = name + " is not readable in " + s.path;
    return false;
  }
  // Target position p and orientation q of the followed frame (q = 1 for a translating frame).
  bool followTarget(Win &s, QVector3D *p, QQuaternion *q, QString *why = nullptr)
  {
    Win::Follow &f = s.follow;
    *q = QQuaternion();
    if (f.kind == 1) {
      if (!f.node)
        for (QObject *n : sceneNodes(viewerOf(s.w)))
          if (matches(n->objectName(), f.object)) { f.node = n; break; }
      if (!f.node) { if (why) *why = "no object matches " + f.object; return false; }
      *p = f.node->property("position").value<QVector3D>();
      if (f.rotate) *q = f.node->property("rotation").value<QQuaternion>().normalized();
    } else if (f.kind == 2) {
      double v[3] = {0, 0, 0};
      for (int i = 0; i < f.variables.size(); ++i)
        if (!followValue(s, f.variables[i], &v[i], why)) return false;
      *p = QVector3D(float(v[0]), float(v[1]), float(v[2]));
    } else {
      return false;
    }
    if (!f.angle.isEmpty()) {
      double a = 0;
      if (!followValue(s, f.angle, &a, why)) return false;
      *q = QQuaternion::fromAxisAndAngle(f.axis, float(std::remainder(a, 2*M_PI)*180/M_PI));  // reduce in double first
    }
    return true;
  }
  // Same centre and orientation. The distance is not compared: the follow never sets it, so a zoom needs no recapture.
  // Orientation by sign-invariant quaternion distance, exact 0 for identical poses (1 - |dot| cancels catastrophically
  // in float32 and failed on ~20% of identical cameras, Neon H1).
  static bool sameCamera(const CameraState &a, const CameraState &b)
  {
    const QQuaternion qa = a.orientation.normalized(), qb = b.orientation.normalized();
    return (a.center - b.center).lengthSquared() <= 1e-12f*(1 + b.distance*b.distance) &&
           qMin((qa - qb).lengthSquared(), (qa + qb).lengthSquared()) <= 1e-10f;
  }
  // Attach the camera to the target frame: centre = p + q(rRel), orientation = q * qRel, the distance stays the user's.
  // A camera the follow did not set (mouse orbit, pan or zoom; animation_camera) is recaptured relative to the target's
  // pose at that moment, so user moves are kept; otherwise the pose depends only on the target's pose (deterministic).
  void applyFollow(QWidget *w)
  {
    Win &s = win(w);
    Win::Follow &f = s.follow;
    if (!f.kind || s.bridgeReload || s.rebuildPending || !visualization(w)) return;
    QQuickWidget *v = viewerOf(w);
    QVector3D p;
    QQuaternion q;
    QString why;
    if (!v) return;
    if (!followTarget(s, &p, &q, &why)) {  // reported by state; camera stays
      f.error = why;
      f.haveLast = false;  // on re-resolution resume rRel/qRel; never recapture against a stale pose (Neon M1)
      return;
    }
    f.error.clear();
    CameraState c = cameraOf(v);
    if (!f.captured || (f.haveLast && !sameCamera(c, f.lastCam))) {
      const QVector3D rp = f.haveLast ? f.lastP : p;
      const QQuaternion rq = f.haveLast ? f.lastQ : q;
      f.rRel = rq.inverted().rotatedVector(c.center - rp);
      f.qRel = (rq.inverted()*c.orientation).normalized();
      f.captured = true;
    }
    f.offset = q.rotatedVector(f.rRel);  // current world offset, reported by state and used by rebuild restores
    CameraState want = c;
    want.center = p + q.rotatedVector(f.rRel);
    want.orientation = (q*f.qRel).normalized();
    if (!sameCamera(c, want) || c.center != want.center) setCamera(v, want);
    f.lastP = p;
    f.lastQ = q;
    f.lastCam = cameraOf(v);
    f.haveLast = true;
  }
  // Every frame of the viewer: runs on the GUI thread before the scene is synchronised for rendering, after OMEdit has
  // moved the nodes for this frame, so the camera moves in the same frame (also for frames grabbed by the bridge).
  void hookFrames(Win &s)
  {
    QQuickWidget *q = viewerOf(s.w);
    QQuickWindow *qw = q ? q->quickWindow() : nullptr;
    if (!qw || s.hooked == qw) return;
    s.hooked = qw;
    QPointer<QWidget> w = s.w.data();
    connect(qw, &QQuickWindow::beforeSynchronizing, this, [this, w]() { if (w) applyFollow(w); }, Qt::DirectConnection);
  }

  // Record the latest clock and camera in a safe context (never while OMEdit is tearing a scene down).
  void track()
  {
    if (!gPinned) return;
    for (QWidget *w : animationWindows()) {
      Win &s = win(w);
      void *vis = visualization(w);
      if (!vis) continue;            // loading
      if (s.rebuildPending || vis != s.vis) {  // rebuild announced by the sentinel, or one it missed
        if (s.vis || s.rebuildPending) afterRebuild(w); else { s.vis = vis; s.generation = qMax(s.generation, 1); }
      }
      const Clock c = clockOf(w);
      if (c.ok) { s.last = c; s.lastAt = nowMs(); }
      if (QQuickWidget *q = viewerOf(w)) s.cam = cameraOf(q);
      arm(s);
      hookFrames(s);
    }
    for (auto it = gWins.begin(); it != gWins.end();) {
      if (it->w) { ++it; continue; }
      stopFollow(*it);  // releases the result reader of a closed window
      it = gWins.erase(it);
    }
  }

  // OMEdit rebuilt the scene (native reload after resimulate, or the user's own reload). It resets the clock to the
  // start, pauses, recreates every node (visibility lost) and retitles the window. Restore what the user had.
  void afterRebuild(QWidget *w)
  {
    Win &s = win(w);
    void *vis = visualization(w);
    if (!vis) return;                                  // not finished yet: the poll or the next request retries
    if (!s.rebuildPending && vis == s.vis) return;     // already handled
    if (s.bridgeReload) return;                        // the bridge's own reload restores explicitly
    const double tDetect = nowMs();
    s.rebuildPending = false;
    s.vis = vis;
    s.generation++;
    QJsonObject r{{"generation", s.generation}, {"source", s.bridgeReload ? "bridge" : "omedit"}};
    if (!s.bridgeReload && s.restore && s.last.ok) {
      const double elapsed = s.last.paused ? 0.0 : (tDetect - s.lastAt) / 1000.0 * s.last.speed;
      double t = s.last.t + elapsed;
      bool play = !s.last.paused;
      const Clock now = clockOf(w);  // the new result's range
      if (t >= now.end) {            // OMEdit stops at the end unless repeating
        if (play && s.last.repeat && now.end > now.start) t = now.start + std::fmod(t - now.start, now.end - now.start);
        else { t = now.end; play = false; }
      }
      seekTo(w, t);
      applyHidden(viewerOf(w), s.hidden);
      if (play) QMetaObject::invokeMethod(w, "playSlotFunction", Qt::DirectConnection);
      r["restoredTime"] = clockOf(w).t;
      r["restoredPlaying"] = play;
      r["restoredHidden"] = int(s.hidden.size());
      r["restore_ms"] = nowMs() - tDetect;
    }
    applyTitle(s);
    s.follow.node = nullptr;  // the old scene's node is gone; re-found in the new scene
    const Clock c = clockOf(w);
    s.last = c; s.lastAt = nowMs();
    s.lastRebuild = r;
    applyFollow(w);
    s.sentinel = nullptr;
    arm(s);
    logLine("rebuild " + QString(QJsonDocument(r).toJson(QJsonDocument::Compact)));
  }

  QJsonObject stateOf(QWidget *w)
  {
    Win &s = win(w);
    QQuickWidget *q = viewerOf(w);
    QJsonObject o{{"ok", true}, {"window", int(animationWindows().indexOf(w))}, {"file", fileNameOf(w)},
                  {"path", s.path}, {"label", s.label}, {"generation", s.generation}, {"restore", s.restore}};
    const Clock c = clockOf(w);
    o["loaded"] = c.ok;
    if (c.ok) {
      o["time"] = c.t; o["startTime"] = c.start; o["stopTime"] = c.end;
      o["playing"] = !c.paused; o["speed"] = c.speed; o["repeat"] = c.repeat;
    }
    if (q) {
      o["camera"] = cameraJson(q);
      o["viewerSize"] = QJsonArray{q->width(), q->height()};
      const QList<QObject *> nodes = sceneNodes(q);
      QJsonArray hidden;
      for (QObject *n : nodes) if (!n->property("visible").toBool()) hidden << n->objectName();
      o["objects"] = int(nodes.size());
      o["hiddenObjects"] = hidden;
    }
    o["hiddenPatterns"] = QJsonArray::fromStringList(QStringList(s.hidden.begin(), s.hidden.end()));
    o["lastRebuild"] = s.lastRebuild;
    const Win::Follow &f = s.follow;
    QJsonObject fo{{"mode", f.kind == 1 ? "object" : f.kind == 2 ? "variables" : "stationary"}};
    if (f.kind == 1) fo["object"] = f.object;
    if (f.kind == 2) fo["variables"] = QJsonArray::fromStringList(f.variables);
    if (f.kind) {
      fo["frame"] = f.rotate || !f.angle.isEmpty() ? "co-rotating" : "translating";
      if (f.rotate) fo["rotate"] = true;
      if (!f.angle.isEmpty()) { fo["angle"] = f.angle; fo["axis"] = v3(f.axis); }
      fo["offset"] = v3(f.offset);
      fo["active"] = f.error.isEmpty();
      if (!f.error.isEmpty()) fo["error"] = f.error;
    }
    o["follow"] = fo;
    return o;
  }

  // ---- ops --------------------------------------------------------------------------------------------------------
  QJsonObject dispatch(const QJsonObject &a)
  {
    const QString op = a.value("op").toString();
    if (op == "status") {
      QJsonArray ws;
      for (QWidget *w : animationWindows()) ws << QJsonObject{{"file", fileNameOf(w)}, {"path", win(w).path}, {"loaded", gPinned ? QJsonValue(visualization(w) != nullptr) : QJsonValue()}};
      return QJsonObject{{"ok", true}, {"exe", gExeName}, {"sha256", gExeSha}, {"pinnedBuild", gPinned}, {"windows", ws},
                         {"pid", qint64(QCoreApplication::applicationPid())}, {"ready", mainWindowShown()}};
    }
    if (!gPinned) return err(QString("unsupported OMEdit build (%1, sha256 %2): the bridge only runs on the allow-listed "
                                     "OMEdit 1.28.0-dev-2213 executables").arg(gExeName, gExeSha));
    if (op == "simulateWithAnimation") {
      // OMEdit's "Simulate with Animation" on the active model. Like OMEdit's own MCP simulate, switch off "save class
      // before simulation" for the call, so an unsaved class does not open a Save As dialog.
      QCheckBox *save = nullptr;
      for (QWidget *x : QApplication::allWidgets())
        if (auto *c = qobject_cast<QCheckBox *>(x))
          // exactly "Save class before simulation" (the Simulation page also has "Close completed ... before simulation")
          if (c->text().startsWith("Save class", Qt::CaseInsensitive) && c->text().contains("before simulation", Qt::CaseInsensitive)) save = c;
      const bool was = save && save->isChecked();
      if (save) save->setChecked(false);
      bool ok = false;
      for (QWidget *x : QApplication::topLevelWidgets())
        if (x->inherits("MainWindow")) ok = QMetaObject::invokeMethod(x, "simulateModelWithAnimation", Qt::DirectConnection);
      if (save) save->setChecked(was);
      return ok ? QJsonObject{{"ok", true}, {"saveOptionFound", save != nullptr}} : err("main window not found");
    }
    if (op == "open") return opOpen(a);
    QString why;
    QWidget *w = target(a, &why);
    if (!w) return err(why);
    {  // a rebuild that finished since the last tick is restored now (we are in a safe context), so every reply is current
      Win &s = win(w);
      void *vis = visualization(w);
      if (vis && (s.rebuildPending || (s.vis && vis != s.vis))) afterRebuild(w);
    }
    if (op == "state") { if (a.contains("path")) win(w).path = a.value("path").toString(); return stateOf(w); }
    if (!visualization(w)) return err("the animation window is still loading");
    if (op == "reload") return opReload(w, a);
    if (op == "control") return opControl(w, a);
    if (op == "camera") return opCamera(w, a);
    if (op == "visibility") return opVisibility(w, a);
    if (op == "frame") return opFrame(w, a);
    if (op == "label") { Win &s = win(w); s.label = a.value("text").toString(); applyTitle(s); return stateOf(w); }
    if (op == "follow") return opFollow(w, a);
    if (op == "close") {  // close an animation window (e.g. one the LLM opened)
      auto *sub = qobject_cast<QMdiSubWindow *>(w->parentWidget());
      if (!sub) return err("not an MDI sub-window");
      stopFollow(win(w));
      gWins.remove(w);
      sub->close();
      return QJsonObject{{"ok", true}, {"closed", true}};
    }
    if (op == "layout") {
      // Maximise the animation sub-window inside OMEdit; optionally size OMEdit's main window ([w, h]) and keep it
      // behind other windows (for disposable instances).
      showPlotting();
      QWidget *main = nullptr;
      for (QWidget *x : QApplication::topLevelWidgets())
        if (x->inherits("MainWindow")) {
          main = x;
          const QJsonArray sz = a.value("mainWindow").toArray();
          if (sz.size() == 2) { x->showNormal(); x->resize(sz[0].toInt(), sz[1].toInt()); }
        }
      showWindow(w, a.value("maximize").toBool(true));
      if (main && a.value("lower").toBool()) main->lower();  // last, so nothing above re-raises it
      return stateOf(w);
    }
    return err("unknown op " + op);
  }

  // OMEdit loads <name>_visual.xml next to <name>_res.mat; without it the load is refused.
  static QString sceneFileOf(const QString &path)
  {
    const QFileInfo fi(path);
    const QString n = fi.fileName();
    if (!n.endsWith("_res.mat")) return QString();
    return fi.dir().filePath(n.left(n.size() - 8) + "_visual.xml");
  }

  // Animation windows live in OMEdit's Plotting perspective; in another perspective (e.g. a fresh OMEdit that has not
  // simulated yet) the viewer has no size and renders nothing. Switch only when the plot area is hidden.
  static void showPlotting()
  {
    QWidget *container = nullptr;
    for (QWidget *x : QApplication::allWidgets())
      if (x->inherits("PlotWindowContainer")) container = x;
    if (container && container->isVisible()) return;
    for (QWidget *top : QApplication::topLevelWidgets())
      if (top->inherits("MainWindow")) {
        QMetaObject::invokeMethod(top, "switchToPlottingPerspectiveSlot", Qt::DirectConnection);  // selects the Plotting tab
        if (container && !container->isVisible())  // the tab was already Plotting, so no change signal: switch directly
          QMetaObject::invokeMethod(top, "perspectiveTabChanged", Qt::DirectConnection, Q_ARG(int, 2));
      }
  }

  // OMEdit's plot area is tabbed: only the current tab is laid out and rendered, and a window added after another one
  // closed can stay a hidden, non-current tab (viewer 0 wide). Show it, make it current, optionally maximise it.
  static void showWindow(QWidget *w, bool maximize)
  {
    auto *sub = qobject_cast<QMdiSubWindow *>(w->parentWidget());
    if (!sub) return;
    if (!sub->isVisible()) sub->show();  // QMdiArea ignores activating a hidden sub-window
    if (sub->mdiArea()) sub->mdiArea()->setActiveSubWindow(sub);
    if (maximize) sub->showMaximized();
  }

  // The plugin (and /status) is up before OMEdit's main window: opening an animation then leaves it unlaid out.
  static bool mainWindowShown()
  {
    for (QWidget *top : QApplication::topLevelWidgets())
      if (top->inherits("MainWindow") && top->isVisible()) return true;
    return false;
  }

  QJsonObject opOpen(const QJsonObject &a)
  {
    if (!mainWindowShown()) return err("OMEdit is still starting (main window not shown yet); retry when /status reports ready");
    const QString path = a.value("path").toString();
    if (!QFileInfo::exists(path)) return err("no such result file: " + path);
    const QString scene = sceneFileOf(path);
    if (scene.isEmpty() || !QFileInfo::exists(scene)) return err("no scene file " + scene + " next to " + path + " (simulate with -d=visxml)");
    showPlotting();
    for (QWidget *w : animationWindows()) {  // already shown (opened by the bridge, or by "Simulate with Animation")
      Win &s = win(w);
      const bool same = (!s.path.isEmpty() && QFileInfo(s.path) == QFileInfo(path)) || (s.path.isEmpty() && fileNameOf(w) == QFileInfo(path).fileName());
      if (same && visualization(w)) {
        s.path = path;
        showWindow(w, false);
        QJsonObject o = stateOf(w);
        o["alreadyOpen"] = true;
        return o;
      }
    }
    QWidget *container = nullptr;
    for (QWidget *x : QApplication::allWidgets())
      if (x->inherits("PlotWindowContainer")) container = x;
    const QList<QWidget *> before = animationWindows();
    if (!container || !QMetaObject::invokeMethod(container, "addAnimationWindow", Qt::DirectConnection))
      return err("cannot create an animation window (PlotWindowContainer not found)");
    QPointer<QWidget> wp;
    for (QWidget *x : animationWindows()) if (!before.contains(x)) wp = x;
    if (!wp) return err("animation window was not created");
    win(wp).path = path;
    win(wp).bridgeReload = true;
    const double t0 = nowMs();
    openFile(wp, path);  // first load may spin OMEdit's own event loop (QML shell); requests queue meanwhile
    if (!wp) return err("the animation window was closed while it was opening");
    Win &s = win(wp);  // re-fetch: never hold a reference across a call that can spin events
    s.bridgeReload = false;
    if (!visualization(wp)) {  // do not leave an empty window behind
      gWins.remove(wp);
      if (auto *sub = qobject_cast<QMdiSubWindow *>(wp->parentWidget())) sub->close();
      return err("OMEdit did not load " + path + " (see OMEdit's Messages)");
    }
    s.vis = visualization(wp);
    s.generation = 1;
    s.sentinel = nullptr;
    arm(s);
    showWindow(wp, false);
    QJsonObject o = stateOf(wp);
    o["open_ms"] = nowMs() - t0;
    return o;
  }

  QJsonObject opReload(QWidget *w, const QJsonObject &a)
  {
    QPointer<QWidget> wp = w;
    const QString path = a.value("path").toString(win(w).path);
    if (path.isEmpty()) return err("reload needs \"path\" (the bridge does not know this window's result file yet)");
    if (!QFileInfo::exists(path)) return err("no such result file: " + path);
    const QString scene = sceneFileOf(path);
    if (scene.isEmpty() || !QFileInfo::exists(scene))
      return err("OMEdit cannot show " + path + ": no scene file " + scene + " next to it; the window is unchanged");
    const bool preserve = a.value("preserve").toBool(true);
    QQuickWidget *q = viewerOf(w);
    if (!q) return err("viewer not found");
    const Clock c = clockOf(w);
    const CameraState cam = cameraOf(q);
    arm(win(w));
    QPointer<QObject> oldScene = win(w).sentinel;
    applyFollow(w);  // capture a pending user move against the pre-reload pose
    win(w).bridgeReload = true;
    win(w).rebuildPending = false;
    const double t0 = nowMs();
    openFile(w, path);  // OMEdit keeps the camera itself only when the path is unchanged
    const double tOpen = nowMs() - t0;
    if (!wp) return err("the animation window was closed during the reload");
    Win &s = win(wp);
    if (!visualization(wp) || (oldScene && !s.rebuildPending)) {
      // OMEdit refused the file and kept the previous scene: never report success; label and path stay as they were.
      s.bridgeReload = false;
      return err("OMEdit did not load " + path + " (see OMEdit's Messages); the window still shows " +
                 (s.path.isEmpty() ? fileNameOf(wp) : s.path));
    }
    if (a.contains("label")) s.label = a.value("label").toString();  // only after a successful load
    s.path = path;
    s.vis = visualization(wp);
    s.rebuildPending = false;
    s.generation++;
    q = viewerOf(wp);
    if (preserve && c.ok && q) {
      setCamera(q, cam);
      const Clock now = clockOf(wp);  // the new result may be shorter: do not play past its end
      const bool atEnd = c.t >= now.end && !c.repeat;
      seekTo(wp, c.t);
      applyHidden(q, s.hidden);
      if (!c.paused && !atEnd) QMetaObject::invokeMethod(wp, "playSlotFunction", Qt::DirectConnection);
    }
    applyTitle(s);
    s.follow.node = nullptr;  // the old scene's node is gone; re-found in the new scene
    s.bridgeReload = false;
    s.last = clockOf(wp); s.lastAt = nowMs();
    s.sentinel = nullptr;
    arm(s);
    s.lastRebuild = QJsonObject{{"generation", s.generation}, {"source", "bridge"}, {"open_ms", tOpen}};
    s.follow.haveLast = false;  // the camera reset or restored by the reload is not a user move (Neon M1)
    applyFollow(wp);
    QJsonObject o = stateOf(wp);
    o["reload_ms"] = nowMs() - t0;
    o["open_ms"] = tOpen;
    return o;
  }

  // {"object": id or prefix} | {"variables": [x, y(, z)]} | {"stop": true}; "keepOffset": keep the current framing.
  QJsonObject opFollow(QWidget *w, const QJsonObject &a)
  {
    Win &s = win(w);
    QQuickWidget *q = viewerOf(w);
    if (!q) return err("viewer not found");
    if (a.contains("path") && s.path.isEmpty()) s.path = a.value("path").toString();
    const QJsonValue obj = a.value("object"), vars = a.value("variables");
    if (a.value("stop").toBool() || (obj.isUndefined() && vars.isUndefined())) { stopFollow(s); return stateOf(w); }  // stationary
    Win::Follow f;
    if (obj.isString() && !obj.toString().isEmpty()) {
      f.kind = 1;
      f.object = obj.toString();
    } else if (vars.isArray() && (vars.toArray().size() == 2 || vars.toArray().size() == 3)) {
      f.kind = 2;
      for (const QJsonValue &v : vars.toArray()) {
        if (!v.isString() || v.toString().isEmpty()) return err("variables must be 2 or 3 names (x, y[, z])");
        f.variables << v.toString();
      }
    } else {
      return err("follow needs \"object\" (a scene object id or prefix), \"variables\" ([x, y] or [x, y, z]) or \"stop\"");
    }
    const QJsonArray off = a.value("offset").toArray();
    if (a.contains("offset") && (off.size() != 3 || !std::isfinite(off[0].toDouble(NAN)) || !std::isfinite(off[1].toDouble(NAN)) ||
                                 !std::isfinite(off[2].toDouble(NAN))))
      return err("offset needs 3 finite numbers");
    // Co-rotating frame: the object's node rotation (rotate), or an angle variable about an axis (default z).
    f.rotate = a.value("rotate").toBool(false);
    if (a.contains("angle") && (!a.value("angle").isString() || a.value("angle").toString().isEmpty()))
      return err("angle needs the name of a result variable (rad)");
    if (a.contains("axis") && !a.contains("angle")) return err("axis applies only with angle");
    f.angle = a.value("angle").toString();
    if (f.rotate && f.kind != 1) return err("rotate needs an object (for point variables give \"angle\")");
    if (f.rotate && !f.angle.isEmpty()) return err("give either rotate or angle, not both");
    if (a.contains("axis")) {
      const QJsonArray ax = a.value("axis").toArray();
      if (ax.size() != 3) return err("axis needs 3 numbers");
      f.axis = QVector3D(float(ax[0].toDouble(NAN)), float(ax[1].toDouble(NAN)), float(ax[2].toDouble(NAN)));
      if (!std::isfinite(f.axis.x()) || !std::isfinite(f.axis.y()) || !std::isfinite(f.axis.z()) || f.axis.length() < 1e-6f)
        return err("axis needs 3 finite numbers, not all zero");
      f.axis.normalize();
    }
    // Validate the new target without disturbing the current follow; switch only when it resolves.
    Win::Follow old = s.follow;
    s.follow = f;
    QVector3D p;
    QQuaternion qb;
    QString why;
    bool ok = followTarget(s, &p, &qb, &why);
    QStringList names = s.follow.variables;
    if (!s.follow.angle.isEmpty()) names << s.follow.angle;
    if (ok && s.follow.reader)
      for (const QString &v : names)
        if (!resultApi().has(s.follow.reader, v.toUtf8().constData())) { ok = false; why = v + " is not a variable of the shown result"; break; }
    if (!ok) {
      if (s.follow.reader && resultApi().ok()) resultApi().close(s.follow.reader);
      s.follow = old;  // the previous follow (and its reader) stays in force
      return err(why);
    }
    if (old.reader && resultApi().ok()) resultApi().close(old.reader);
    const CameraState c = cameraOf(q);
    if (a.contains("offset")) s.follow.offset = QVector3D(float(off[0].toDouble()), float(off[1].toDouble()), float(off[2].toDouble()));
    else s.follow.offset = a.value("keepOffset").toBool(false) ? c.center - p : QVector3D();
    s.follow.rRel = qb.inverted().rotatedVector(s.follow.offset);  // the offset and the view are fixed in the target's frame
    s.follow.qRel = (qb.inverted()*c.orientation).normalized();
    s.follow.captured = true;
    hookFrames(s);
    applyFollow(w);
    return stateOf(w);
  }

  QJsonObject opControl(QWidget *w, const QJsonObject &a)
  {
    Win &s = win(w);
    if (a.contains("restore")) s.restore = a.value("restore").toBool();
    if (a.contains("speed")) {
      const double v = a.value("speed").toDouble();
      if (!(v > 0)) return err("speed must be > 0");
      for (QComboBox *c : w->findChildren<QComboBox *>())
        if (c->isEditable()) c->lineEdit()->setText(QString::number(v, 'g', 12));  // -> setSpeedSlotFunction
    }
    if (a.contains("repeat")) {
      for (QAction *act : w->findChildren<QAction *>())
        if (act->isCheckable() && act->isChecked() != a.value("repeat").toBool() && act->text().contains("Repeat", Qt::CaseInsensitive))
          act->trigger();  // toggles and emits triggered(bool) -> repeatSlotFunciton
    }
    if (a.contains("time")) seekTo(w, a.value("time").toDouble());
    if (a.contains("play"))
      QMetaObject::invokeMethod(w, a.value("play").toBool() ? "playSlotFunction" : "pauseSlotFunction", Qt::DirectConnection);
    s.last = clockOf(w); s.lastAt = nowMs();
    applyFollow(w);  // the reply already shows the followed view, also when no frame is being rendered
    return stateOf(w);
  }

  QJsonObject opCamera(QWidget *w, const QJsonObject &a)
  {
    QQuickWidget *q = viewerOf(w);
    if (!q) return err("viewer not found");
    if (a.contains("view")) {
      const QString v = a.value("view").toString();
      QComboBox *box = nullptr;
      for (QComboBox *c : w->findChildren<QComboBox *>()) if (!c->isEditable()) box = c;
      const int i = box ? box->findText(v, Qt::MatchFixedString) : -1;
      if (i < 0) return err("unknown view " + v + " (Isometric, Side, Front, Top)");
      { const QSignalBlocker b(box); box->setCurrentIndex(i); }
      QMetaObject::invokeMethod(w, "setPerspective", Qt::DirectConnection, Q_ARG(int, i));
    }
    if (a.value("fit").toBool()) fn<void (*)(void *)>(VA_fitToScene)(q);
    if (a.contains("set")) {
      const QJsonObject c = a.value("set").toObject();
      CameraState st = cameraOf(q);
      const QJsonArray ce = c.value("center").toArray(), ori = c.value("orientation").toArray();
      if (ce.size() == 3) st.center = QVector3D(ce[0].toDouble(), ce[1].toDouble(), ce[2].toDouble());
      for (const QJsonValue &v : ce) if (!std::isfinite(v.toDouble(NAN))) return err("camera center must be 3 finite numbers");
      for (const QJsonValue &v : ori) if (!std::isfinite(v.toDouble(NAN))) return err("camera orientation must be 4 finite numbers");
      if ((!ce.isEmpty() && ce.size() != 3) || (!ori.isEmpty() && ori.size() != 4)) return err("center needs 3 numbers, orientation 4 [w,x,y,z]");
      if (ori.size() == 4) {  // keep an already-unit quaternion bit-exact (a saved pose must round-trip exactly)
        QQuaternion qn(ori[0].toDouble(), ori[1].toDouble(), ori[2].toDouble(), ori[3].toDouble());
        if (qn.lengthSquared() < 1e-12f) return err("camera orientation must not be zero");
        if (qAbs(qn.length() - 1.0f) > 1e-2f) qn.normalize();  // OMEdit's own orientations drift ~1e-5 from unit
        st.orientation = qn;
      }
      if (c.contains("distance")) {
        const double d = c.value("distance").toDouble(NAN);
        if (!(d > 0) || !std::isfinite(d)) return err("camera distance must be a positive number");
        st.distance = float(d);
      }
      setCamera(q, st);
    }
    for (const char *k : {"orbit", "pan"})
      if (a.contains(k)) {
        const QJsonArray v = a.value(k).toArray();
        if (v.size() != 2 || !std::isfinite(v[0].toDouble(NAN)) || !std::isfinite(v[1].toDouble(NAN)))
          return err(QString(k) + " needs 2 finite numbers");
      }
    if (a.contains("orbit")) {
      const QJsonArray o = a.value("orbit").toArray();
      fn<void (*)(void *, float, float)>(VA_orbitCamera)(q, float(o.at(0).toDouble()), float(o.at(1).toDouble()));
    }
    if (a.contains("pan")) {
      const QJsonArray p = a.value("pan").toArray();
      fn<void (*)(void *, float, float)>(VA_panCamera)(q, float(p.at(0).toDouble()), float(p.at(1).toDouble()));
    }
    if (a.contains("zoom")) {
      const double f = a.value("zoom").toDouble();
      if (!(f > 0)) return err("zoom must be > 0 (2 = twice as close)");
      CameraState st = cameraOf(q);
      st.distance = float(qMax(1e-6, st.distance / f));
      setCamera(q, st);
    }
    applyFollow(w);  // recapture a move while following, so the reply's follow.offset is current (Neon H2)
    win(w).cam = cameraOf(q);
    return stateOf(w);
  }

  QJsonObject opVisibility(QWidget *w, const QJsonObject &a)
  {
    Win &s = win(w);
    QQuickWidget *q = viewerOf(w);
    const QList<QObject *> nodes = sceneNodes(q);
    QJsonObject unmatched;
    auto count = [&](const QString &p) { int n = 0; for (QObject *o : nodes) n += matches(o->objectName(), p); return n; };
    for (const QJsonValue &v : a.value("hide").toArray()) {
      if (!count(v.toString())) unmatched[v.toString()] = "matches no object";
      else s.hidden.insert(v.toString());
    }
    for (const QJsonValue &v : a.value("show").toArray()) {
      const QString p = v.toString();
      if (!count(p)) { unmatched[p] = "matches no object"; continue; }
      for (auto it = s.hidden.begin(); it != s.hidden.end();) it = (matches(*it, p) || matches(p, *it)) ? s.hidden.erase(it) : std::next(it);
    }
    if (a.value("showAll").toBool()) s.hidden.clear();
    applyHidden(q, s.hidden);
    QJsonObject o = stateOf(w);
    if (a.value("list").toBool()) {
      QJsonArray ids; for (QObject *n : nodes) ids << n->objectName(); o["objectIds"] = ids;
    }
    if (!unmatched.isEmpty()) { o["ok"] = false; o["error"] = "some patterns matched no object"; o["unmatched"] = unmatched; }
    return o;
  }

  QJsonObject opFrame(QWidget *w, const QJsonObject &a)
  {
    QQuickWidget *q = viewerOf(w);
    if (!q) return err("viewer not found");
    if (q->width() < 2 || q->height() < 2)  // an empty image is not a frame
      return err(QString("the animation viewer is not visible (%1x%2): show OMEdit's Plotting perspective, un-minimise the window, or use layout")
                   .arg(q->width()).arg(q->height()));
    if (auto *sub = qobject_cast<QMdiSubWindow *>(w->parentWidget()))  // a background tab is not laid out: a squashed strip
      if (QMdiArea *m = sub->mdiArea())
        if (m->viewMode() == QMdiArea::TabbedView && m->currentSubWindow() != sub)
          return err("this animation is a background tab in OMEdit; call layout (or open) to make it the current tab first");
    const Clock before = clockOf(w);
    const bool at = a.contains("time");
    if (at) {
      if (!before.paused) QMetaObject::invokeMethod(w, "pauseSlotFunction", Qt::DirectConnection);
      seekTo(w, a.value("time").toDouble());
    }
    const Clock shown = clockOf(w);
    applyFollow(w);
    const double t0 = nowMs();
    QImage img = q->grabFramebuffer();  // renders a fresh frame of the current scene state
    const double grabMs = nowMs() - t0;
    if (img.isNull()) return err("the animation viewer returned no image");
    if (at && a.value("restore").toBool(true)) {
      seekTo(w, before.t);
      if (!before.paused) QMetaObject::invokeMethod(w, "playSlotFunction", Qt::DirectConnection);
    }
    { Win &s = win(w); s.last = clockOf(w); s.lastAt = nowMs(); }
    applyFollow(w);
    const int maxW = a.value("maxWidth").toInt(0);
    if (maxW > 0 && img.width() > maxW) img = img.scaledToWidth(maxW, Qt::SmoothTransformation);
    QByteArray png;
    QBuffer b(&png);
    b.open(QIODevice::WriteOnly);
    img.save(&b, "PNG");
    QJsonObject o = stateOf(w);
    o["frameTime"] = shown.t;
    o["frameSize"] = QJsonArray{img.width(), img.height()};
    o["grab_ms"] = grabMs;
    o["png_ms"] = nowMs() - t0 - grabMs;
    if (a.contains("save")) {
      QFile f(a.value("save").toString());
      if (!f.open(QIODevice::WriteOnly) || f.write(png) != png.size()) return err("cannot write " + f.fileName() + ": " + f.errorString());
      o["saved"] = f.fileName();
    } else {
      o["png"] = QString::fromLatin1(png.toBase64());
    }
    return o;
  }
};

}  // namespace

class SollabBridgePlugin : public QGenericPlugin
{
  Q_OBJECT
  Q_PLUGIN_METADATA(IID QGenericPluginFactoryInterface_iid FILE "bridge.json")
public:
  QObject *create(const QString &, const QString &) override { return new Bridge; }
};

#include "bridge.moc"
