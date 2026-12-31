"""Requires Python Playwright and Chromium. Run from the project root."""
from pathlib import Path
import csv
from playwright.sync_api import sync_playwright

with sync_playwright() as p:
    browser=p.chromium.launch()
    page=browser.new_page()
    errors=[]
    page.on("pageerror",lambda e: errors.append(str(e)))
    page.goto(Path("results/CCSS_Phase_Study.html").resolve().as_uri())
    for width in (1280,375):
        page.set_viewport_size({"width":width,"height":920})
        for method in ("MRMP","SOMP"):
            page.get_by_role("button",name=method,exact=True).click()
            for metric in ["f1","exact","pf","iterations","union_size"]:
                page.locator("#metric").select_option(metric)
                for step in page.locator("#steps button").all():
                    step.click()
                    assert page.locator(".plot circle").count()==24
                    assert page.locator(".stats strong").count()==6
                    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
                    assert "NaN" not in page.locator("#cards").inner_text()
        page.locator("[data-method=MRMP]").click()
        page.locator("#metric").select_option("f1")
        page.get_by_role("button",name="-5",exact=True).click()
        assert page.locator(".stats strong").all_inner_texts()[:2]==["0.602","0.873"]
    with page.expect_download() as saved:
        page.locator("#export").click()
    with open(saved.value.path(),encoding="utf8") as handle:
        assert len(list(csv.DictReader(handle)))==24
    browser.close()
    assert not errors,errors
print("120 desktop and mobile states passed. CSV exported.")
