import http.server, os, sys
TOKEN, ROOT, PORT = sys.argv[1], "/root/st", 8000


def resolve(p):
    p = p.split("?")[0]
    pre = "/" + TOKEN + "/"
    if not p.startswith(pre):
        return None
    rel = p[len(pre):]
    parts = rel.split("/")
    if not rel or any(x in ("", ".", "..") for x in parts):
        return None
    return os.path.join(ROOT, *parts)


class H(http.server.BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def _send(self, code, body=b""):
        self.send_response(code)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_PUT(self):
        f = resolve(self.path)
        if f is None:
            return self._send(403, b"no")
        n = int(self.headers.get("Content-Length", "0"))
        os.makedirs(os.path.dirname(f), exist_ok=True)
        left = n
        with open(f + ".part", "wb") as fh:
            while left > 0:
                b = self.rfile.read(min(1 << 20, left))
                if not b:
                    break
                fh.write(b)
                left -= len(b)
        if left:
            os.remove(f + ".part")
            return self._send(400, b"short")
        os.replace(f + ".part", f)
        self._send(201, b"ok %d" % n)

    def do_GET(self):
        f = resolve(self.path)
        if f is None or not os.path.isfile(f):
            return self._send(404, b"no")
        with open(f, "rb") as fh:
            self._send(200, fh.read())

    def log_message(self, *a):
        pass


http.server.ThreadingHTTPServer(("0.0.0.0", PORT), H).serve_forever()
