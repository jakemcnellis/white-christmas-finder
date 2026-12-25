# white-christmas-finder
Made by jakemcnellis a nursing student to bring cheer to the end of your year!

**Live site:** https://jakemcnellis.github.io/white-christmas-finder/

Tap anywhere in the US to see your chance of a white Christmas and of seeing flakes fall.

## How it stays fresh
- **Radar:** the "Live radar" button loads NOAA's MRMS radar mosaic straight from NOAA in your browser and refreshes it every 5 minutes.
- **Forecasts:** `.github/workflows/update.yml` runs every 10 minutes. It pulls the newest HRRR, RRFS and National Blend of Models runs from NOAA Open Data on AWS (free, no keys), rebuilds `data/*.json` with `pipeline/refresh.py` and `pipeline/nbm.py`, and redeploys the site to the `gh-pages` branch only when the data changed. The open page checks for new data every 5 minutes.
- The job stops pulling new data after 7 AM ET Dec 26, 2026, and the page becomes a keepsake.

## Layout
- `site/`: the page (`index.html`, `thumb.png`) and its starting data.
- `pipeline/`: GRIB download (`fetch.py`, byte ranges via `.idx`), reader (`rd.py`), HRRR/RRFS hourly snow fields (`refresh.py`), blend fields (`nbm.py`).
- `seed/cache/`: per-hour "snow falling" grids from runs already past, used on the first workflow run.

Data: NOAA (HRRR, RRFS, NBM, MRMS radar, 1991-2020 Climate Normals). Experimental and for fun: for real decisions use weather.gov.
