"""Print a reveal.js deck to PDF with Chrome (DevTools protocol, keeps the 16:9 page size).
Usage (from the project root): .venv/bin/python theme/make_pdf.py "$PWD/TA1/TA1_v2.html" TA1/TA1_v2.pdf"""
import base64, json, subprocess, sys, tempfile, time, urllib.request
from tornado.ioloop import IOLoop
from tornado.websocket import websocket_connect

html, out = sys.argv[1], sys.argv[2]
chrome = subprocess.Popen(["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome", "--headless=new",
                           "--disable-gpu", "--remote-debugging-port=9333", "--user-data-dir=" + tempfile.mkdtemp(),
                           "about:blank"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
try:
    for _ in range(50):
        try:
            tabs = json.load(urllib.request.urlopen("http://127.0.0.1:9333/json")); break
        except Exception:
            time.sleep(0.2)
    ws_url = [t for t in tabs if t["type"] == "page"][0]["webSocketDebuggerUrl"]

    async def run():
        ws = await websocket_connect(ws_url, max_message_size=500 * 2**20)
        n = 0
        async def call(method, **params):
            nonlocal n
            n += 1; my = n
            ws.write_message(json.dumps({"id": my, "method": method, "params": params}))
            while True:
                msg = json.loads(await ws.read_message())
                if msg.get("id") == my:
                    return msg
        await call("Page.enable")
        await call("Page.navigate", url=f"file://{html}?print-pdf")
        import asyncio; await asyncio.sleep(12)
        r = await call("Page.printToPDF", printBackground=True, preferCSSPageSize=True, marginTop=0, marginBottom=0,
                       marginLeft=0, marginRight=0)
        open(out, "wb").write(base64.b64decode(r["result"]["data"]))
    IOLoop.current().run_sync(run, timeout=180)
finally:
    chrome.terminate()
