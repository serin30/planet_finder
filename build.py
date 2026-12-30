"""Put results.json into the presentation."""
page = open("template.html", encoding="utf-8").read()
data = open("results.json", encoding="utf-8").read()
open("index.html", "w", encoding="utf-8").write(page.replace("__DATA__", data))
