"""Browser smoke test: real structure, Streamlit controls and rendered assessment."""
from pathlib import Path
import runpy
VERSION=runpy.run_path(str(Path(__file__).resolve().parents[1]/'panbio'/'__init__.py'))['__version__']
from playwright.sync_api import sync_playwright, expect

with sync_playwright() as p:
    browser=p.chromium.launch(headless=True,args=["--no-sandbox","--disable-dev-shm-usage"])
    page=browser.new_page(viewport={"width":1440,"height":1000})
    page.set_default_timeout(30000)
    page.goto("http://127.0.0.1:8501")
    expect(page.get_by_text(f"Molecular Structure Intelligence | v{VERSION}",exact=True)).to_be_visible()
    page.get_by_text("Structural geometry",exact=True).click()
    page.get_by_role("button",name="Analyse structure").click()
    expect(page.get_by_text("Backbone stereochemistry — experimental preview",exact=True)).to_be_visible(timeout=120000)
    page.get_by_text("psi",exact=True).click()
    expect(page.get_by_text("Psi (degrees)",exact=True)).to_be_visible(timeout=120000)
    expect(page.get_by_text("Assessment coverage:",exact=False).first).to_be_visible(timeout=120000)
    expect(page.get_by_text("Reference residue category",exact=True)).to_be_visible()
    expect(page.get_by_role("button",name="Download CSV").first).to_be_visible()
    buttons=page.get_by_role("button",name="Download PNG",exact=True)
    expect(buttons).to_have_count(4,timeout=120000)
    with page.expect_download() as download_info:
        buttons.first.click()
    download=download_info.value
    assert download.suggested_filename.endswith(".png")
    from PIL import Image
    with Image.open(download.path()) as im:
        assert im.format=="PNG"
        assert abs(im.info["dpi"][0]-600)<1
    expect(page.get_by_role("button",name="Download SVG",exact=True)).to_have_count(0)
    assert page.locator('[data-testid="stException"]').count()==0
    assert "Reference assessment unavailable" not in page.locator("body").inner_text()
    Path("browser-artifacts").mkdir(exist_ok=True)
    page.screenshot(path="browser-artifacts/structural-geometry.png",full_page=True)
    print("Browser smoke test passed: version, 1HCK analysis, psi inspector, empirical assessment and exports.")
    browser.close()
