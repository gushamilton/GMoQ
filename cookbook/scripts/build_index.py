"""Collect recipe front matter and render a static, filterable index before Quarto."""
from pathlib import Path
from html import escape
import json
import re

root = Path(__file__).resolve().parents[1]
items = []
for path in (root / "recipes").glob("*.qmd"):
    header = path.read_text().split("---", 2)[1]
    fields = {}
    for key in ("title", "family", "summary", "example", "order", "keywords"):
        match = re.search(r"^" + key + r": (.+)$", header, re.M)
        fields[key] = json.loads(match[1]) if match else ""
    fields["slug"] = path.stem
    items.append(fields)
items.sort(key=lambda row: (row["order"], row["title"]))
(root / "assets/catalog.js").write_text("window.cookbookModels=" + json.dumps(items, ensure_ascii=False) + ";\n")
families = list(dict.fromkeys(row["family"] for row in items))
filters = '<button class="family-filter active" type="button" data-family="All" aria-pressed="true">All models</button>'
for family in families:
    filters += f'<button class="family-filter" type="button" data-family="{escape(family)}" aria-pressed="false">{escape(family)}</button>'
cards = []
for m in items:
    s, f = m["slug"], escape(m["family"])
    thumb = root / "assets" / (s + "-thumb.svg")
    image_path = thumb.name if thumb.exists() else "generic-thumb.svg"
    cards.append(f"""<a class="recipe-card" href="recipes/{s}.html" data-family="{f}">
    <div class="thumbnail tone-{s}"><img alt="" src="assets/{image_path}" loading="lazy"><span class="thumb-example">{escape(m['example'])}</span></div>
    <div class="card-content"><span class="family-name">{f}</span><h3>{escape(m['title'])}</h3><p>{escape(m['summary'])}</p><span class="card-open" aria-hidden="true">↗</span></div></a>""")
hero = (root / "templates/model-index.html").read_text()
rendered = hero.replace("{{filters}}", filters).replace("{{cards}}", "\n".join(cards)).replace("{{count}}", str(len(items)))
(root / "_includes").mkdir(exist_ok=True)
(root / "_includes/model-index.html").write_text(rendered)
