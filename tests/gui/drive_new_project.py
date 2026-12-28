#!/usr/bin/env python3
"""Make a project from nothing in the Wafer Fab page, in a real browser: draw, save, simulate.

    drive_new_project.py URL OUT [--channel chrome] [--devices gate_cap,drain_diode]

URL is the address the server prints (http://localhost:8765/fab.html#t=...). The script clicks
"New project…" → New layout, makes the gate of the drawn transistor longer in the layout editor,
draws a rectangle and takes it back, saves (Ctrl+S), runs the project's 1D devices and reads their
results. Then it makes a second project from the first one's GDS file. Screenshots and summary.json go
to OUT.

Exit code: 0 everything worked and the page showed no error, 1 otherwise.
"""
import argparse
import json
from pathlib import Path
import sys
import time

from playwright.sync_api import sync_playwright

GATE = 0.8      # µm; the drawn one is 1 µm


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("url")
    p.add_argument("out", type=Path)
    p.add_argument("--channel", default="chrome", help="installed browser: chrome or msedge")
    p.add_argument("--devices", default="gate_cap,drain_diode", help="the devices of the new project to run")
    p.add_argument("--minutes", type=float, default=15)
    a = p.parse_args()
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")     # the page's symbols on a Windows console
    a.out.mkdir(parents=True, exist_ok=True)
    problems, console = [], []
    started = time.monotonic()
    name = time.strftime("drawn_%H%M%S")

    def say(text):
        print(f"[{time.monotonic() - started:5.0f} s] {text}", flush=True)

    def check(ok, text):
        say(("ok    " if ok else "FAIL  ") + text)
        if not ok:
            problems.append(text)

    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel=a.channel, headless=True,
                                     args=["--use-angle=swiftshader", "--enable-unsafe-swiftshader"])
        page = browser.new_context(viewport={"width": 1600, "height": 1000}).new_page()
        page.on("pageerror", lambda e: console.append(f"page error: {e}"))
        page.on("console", lambda m: console.append(f"console {m.type}: {m.text}") if m.type == "error" else None)
        page.on("dialog", lambda d: d.accept())
        page.goto(a.url)
        page.wait_for_selector("#new-project")

        def shot(file):
            page.screenshot(path=str(a.out / f"{file}.png"))

        def ask(route, **body):
            return page.evaluate("async ([route, body]) => (await import('/js/api.js')).post(route, body)", [route, body])

        def deck():
            return page.get_attribute("#deck-name", "title")

        def shapes(cell="NMOS"):
            return next(c for c in ask("fab/layout", path=deck())["cells"] if c["name"] == cell)["shapes"]

        def poly_widths():
            boxes = [[x for x, _ in s["p"]] for s in shapes() if s["k"] == "poly" and (s["l"], s["d"]) == (2, 0)]
            return [round(max(x) - min(x), 6) for x in boxes]

        # New project… → New layout: the editor opens with the transistor
        page.click("#new-project")
        page.fill("#np-name", name)
        shot("1-new-project")
        page.get_by_role("button", name="Create", exact=True).click()
        editor = page.locator(".lay-box")
        editor.wait_for(timeout=30000)
        page.wait_for_timeout(800)
        check(deck().endswith(f"/{name}/process.in"), f"the new project is open: {deck()}")
        shot("2-layout-editor")

        # the canvas shows X 0 to 8 and Y -3 to 3 µm, fitted to 86 %; 1.5 µm above the centre is the gate alone
        canvas = editor.locator("canvas.lay-canvas")
        box = canvas.bounding_box()
        scale = 0.86 * min(int(box["width"]) / 8, int(box["height"]) / 6)

        def at(x, y):
            return box["x"] + box["width"] / 2 + (x - 4) * scale, box["y"] + box["height"] / 2 - y * scale

        page.mouse.click(*at(4, 1.5))
        width = editor.locator("input[data-k=w]")
        check(width.count() == 1 and width.input_value() == "1", "a click on the gate selects it and shows its width, 1 µm")
        width.fill(str(GATE))
        width.press("Enter")

        # draw a rectangle on the active layer, and take it back
        page.keyboard.press("r")
        page.mouse.move(*at(1.2, 2.6))
        page.mouse.down()
        page.mouse.move(*at(2.0, 2.9), steps=4)
        page.mouse.up()
        drawn = editor.locator("input[data-k=w]").input_value()
        check(drawn == "0.8", f"a dragged rectangle lands on the grid ({drawn} µm wide)")
        page.keyboard.press("Control+z")
        page.keyboard.press("v")
        page.keyboard.press("Control+s")
        page.wait_for_function("document.getElementById('toast')?.textContent.startsWith('Saved ')", timeout=30000)
        check(poly_widths() == [GATE], f"the GDS file has the new gate length: {poly_widths()} µm")
        check(len(shapes()) == 9, f"undo took the rectangle back: {len(shapes())} shapes")
        shot("3-layout-saved")
        editor.get_by_role("button", name="Close", exact=True).last.click()
        check(page.locator(".lay-box").count() == 0, "the editor closes")

        # run the 1D devices
        want = [d for d in a.devices.split(",") if d]
        panel = page.locator("#inspector-body")
        chips = panel.locator("section, .section").filter(has_text="Devices (mask sets)").first.locator(".chips").first
        for _ in range(20):      # one click at a time: the page draws the panel again after each
            boxes = [(b, b.inner_text().strip().split(" (")[0], b.locator("input").is_checked()) for b in chips.locator("label").all()]
            wrong = [b for b, n, on in boxes if n in want and not on] + [b for b, n, on in boxes if n not in want and on]
            if not wrong:
                break
            wrong[0].click()
            page.wait_for_timeout(700)
        panel.get_by_role("button", name="Save design").click()
        page.wait_for_timeout(1000)
        page.click("#run-all")
        page.wait_for_selector("body.running", timeout=20000)
        say(f"running {', '.join(want)}")
        page.wait_for_function("!document.body.classList.contains('running')", timeout=a.minutes * 60000)
        page.wait_for_timeout(2500)
        tree = ask("fab/open", path=deck())["tree"]
        bad = [n for n in tree["nodes"] if n["status"] != "ok"]
        check(tree["nodes"] and not bad, f"{len(tree['nodes']) - len(bad)} of {len(tree['nodes'])} nodes finished")
        page.click("#view-switch button[data-view=results]")
        page.wait_for_selector("table.results tbody tr", timeout=120000)
        table = page.locator("table.results").first.inner_text()
        rows = page.locator("table.results tbody tr").count()
        check(rows >= len(want) and all(d in table for d in want), f"the Results table has {rows} rows with {', '.join(want)}")
        shot("4-results")
        page.click("#view-switch button[data-view=cells]")

        # New project… → My GDS file: the first project's layout, without a layer file (its masks are L1 … L4)
        gds = deck().replace("process.in", f"layout/{name}.gds")
        page.click("#new-project")
        page.fill("#np-name", name + "_own")
        page.locator("input[name=np-layout][value=gds]").check()
        page.fill("#np-gds", gds)
        page.get_by_role("button", name="Create", exact=True).click()
        page.wait_for_function("name => document.getElementById('deck-name').title.includes('/' + name + '/')", arg=name + "_own")
        page.get_by_text("Device layouts").first.wait_for(timeout=30000)
        shot("5-own-gds")
        text = ask("fab/open", path=deck())["text"]
        check(all(f"mask name=L{n} gds={n}/0" in text for n in (1, 2, 3, 4)), "a mask card for each layer of the GDS file")
        page.keyboard.press("Escape")
        browser.close()

    problems += [c for c in console if "favicon" not in c]
    (a.out / "summary.json").write_text(json.dumps({"project": name, "problems": problems}, indent=1) + "\n")
    say(f"{len(problems)} problem(s)")
    for text in problems:
        print("  PROBLEM", text)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
