"""Headless screenshots of a concept for self-checking.

Usage: python _tools/shot.py URL OUT.png [W H] [--scroll Y] [--wait S] [--click SEL]
"""

import argparse
import sys

from playwright.sync_api import sync_playwright

ap = argparse.ArgumentParser()
ap.add_argument("url")
ap.add_argument("out")
ap.add_argument("w", nargs="?", type=int, default=1440)
ap.add_argument("h", nargs="?", type=int, default=900)
ap.add_argument("--scroll", type=int, default=0)
ap.add_argument("--wait", type=float, default=2.5)
ap.add_argument("--click", default="")
ap.add_argument("--full", action="store_true")
a = ap.parse_args()
with sync_playwright() as p:
    b = p.chromium.launch(
        channel="msedge",
        args=[
            "--use-gl=angle",
            "--use-angle=swiftshader",
            "--enable-unsafe-swiftshader",
            "--ignore-gpu-blocklist",
        ],
    )
    pg = b.new_page(viewport={"width": a.w, "height": a.h})
    msgs = []
    pg.on(
        "console",
        lambda m: msgs.append(f"[{m.type}] {m.text}") if m.type in ("error", "warning") else None,
    )
    pg.on("pageerror", lambda e: msgs.append(f"[pageerror] {e}"))
    pg.goto(a.url, wait_until="load")
    pg.wait_for_timeout(int(a.wait * 1000))
    if a.click:
        pg.click(a.click)
        pg.wait_for_timeout(int(a.wait * 1000))
    if a.scroll:
        pg.mouse.wheel(0, a.scroll)
        pg.wait_for_timeout(int(a.wait * 1000))
    pg.screenshot(path=a.out, full_page=a.full)
    b.close()
print("\n".join(msgs[:20]) or "no console errors", file=sys.stdout)
