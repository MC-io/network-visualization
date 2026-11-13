import argparse
import json
import threading
import uuid
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from json_files import load_json, save_json

API_PATH = "/api/new-stops"


class NewStopsFile:
    """The stops added on the map, saved to a JSON file after every change."""

    def __init__(self, path):
        self.path = Path(path)
        self.lock = threading.Lock()

    def _load(self):
        return load_json(self.path) if self.path.exists() else []

    def all(self):
        with self.lock:
            return self._load()

    def add(self, lat, lng):
        with self.lock:
            stops = self._load()
            stop = {"id": uuid.uuid4().hex[:12], "lat": lat, "lng": lng, "created": datetime.now().isoformat(timespec="seconds")}
            stops.append(stop)
            save_json(stops, self.path)
            return stop

    def delete(self, stop_id):
        with self.lock:
            stops = self._load()
            remaining = [stop for stop in stops if stop["id"] != stop_id]
            if len(remaining) == len(stops):
                return False
            save_json(remaining, self.path)
            return True


def make_handler(map_path, new_stops):
    class Handler(BaseHTTPRequestHandler):
        def _send(self, status, body=b"", content_type="application/json"):
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _send_json(self, status, data):
            self._send(status, json.dumps(data).encode())

        def do_GET(self):
            if self.path in ("/", f"/{map_path.name}"):
                self._send(200, map_path.read_bytes(), "text/html; charset=utf-8")
            elif self.path == API_PATH:
                self._send_json(200, new_stops.all())
            elif self.path == "/favicon.ico":
                self._send(204)
            else:
                self._send(404, b"Not found", "text/plain")

        def do_POST(self):
            if self.path != API_PATH:
                return self._send(404, b"Not found", "text/plain")
            try:
                body = json.loads(self.rfile.read(int(self.headers.get("Content-Length", 0))))
                lat, lng = float(body["lat"]), float(body["lng"])
                if not (-90 <= lat <= 90 and -180 <= lng <= 180):
                    raise ValueError
            except (ValueError, KeyError, TypeError):
                return self._send(400, b"Expected JSON with valid lat and lng", "text/plain")
            self._send_json(201, new_stops.add(lat, lng))

        def do_DELETE(self):
            prefix = API_PATH + "/"
            if not self.path.startswith(prefix):
                return self._send(404, b"Not found", "text/plain")
            if new_stops.delete(self.path[len(prefix):]):
                self._send(204)
            else:
                self._send(404, b"No new stop with that id", "text/plain")

    return Handler


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Serve the map and save the stops added on it")
    parser.add_argument("map", help="Map HTML made by build_stops.py --map, e.g. stops.html")
    parser.add_argument("--new-stops", default="new_stops.json", help="File to save added stops in (default: new_stops.json)")
    parser.add_argument("--port", type=int, default=8000, help="Port to serve on (default: 8000)")
    args = parser.parse_args()
    if not Path(args.map).is_file():
        parser.error(f"{args.map} not found; create it first with build_stops.py --map {args.map}")

    # Only reachable from this computer
    server = ThreadingHTTPServer(("127.0.0.1", args.port), make_handler(Path(args.map), NewStopsFile(args.new_stops)))
    print(f"Open http://localhost:{args.port}  (new stops are saved to {args.new_stops}; Ctrl+C to stop)")
    server.serve_forever()
