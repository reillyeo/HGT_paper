import pandas as pd
import networkx as nx
from pyvis.network import Network
from networkx.algorithms import community

# ----------------------------
# PARAMETERS
# ----------------------------
ANI_THRESHOLD = 0.95   # adjust this
OUTPUT_HTML = "plasmid_network_filtered.html"

# ----------------------------
# LOAD DATA
# ----------------------------
ani = pd.read_csv("ani_output_filtered.tsv", sep="\t")
meta = pd.read_csv("network_metadata.csv", sep=",")

# ----------------------------
# FILTER EDGES
# ----------------------------
#ani_filtered = ani[ani["ANI"] >= ANI_THRESHOLD]
# keep only top N edges per node
TOP_N = 5
ani_filtered = ani[ani["Ref_name"] != ani["Query_name"]]
# ----------------------------
# BUILD GRAPH
# ----------------------------
G = nx.Graph()

# Add edges
for _, row in ani_filtered.iterrows():
    G.add_edge(row["Ref_name"], row["Query_name"], weight=row["ANI"])

# ----------------------------
# ADD NODE METADATA
# ----------------------------
meta_dict = meta.set_index("Query_name").to_dict(orient="index")

for node in G.nodes():
    if node in meta_dict:
        for key, value in meta_dict[node].items():
            G.nodes[node][key] = value

# ----------------------------
# COLOR MAPPING (host taxonomy)
# ----------------------------
unique_hosts = list(meta["tax_annotation"].dropna().unique())
color_map = {host: f"hsl({i*360/len(unique_hosts)},70%,60%)"
             for i, host in enumerate(unique_hosts)}
color_map["Unclassified"] = "#bdbdbd"

# ----------------------------
# BUILD PYVIS NETWORK
# ----------------------------
net = Network(height="5000px", width="5700px", bgcolor="#ffffff", font_color="rgba(0,0,0,0)")

for node in G.nodes():
    data = G.nodes[node]

    host = data.get("tax_annotation", "unknown")

    color = color_map.get(host, "#cccccc")

    title = f"""
    <b>{node}</b><br>
    Host: {host}
    """

    net.add_node(node,
                 label=node,
                 color=color,
                 title=title)

# Add edges
for u, v, data in G.edges(data=True):
    net.add_edge(u, v, value=data["weight"])

# ----------------------------
# PHYSICS SETTINGS (layout)
# ----------------------------
net.force_atlas_2based()

# ----------------------------
# SAVE OUTPUT
# ----------------------------
net.write_html(OUTPUT_HTML)

# ----------------------------
# ADD HOST TAXONOMY LEGEND
# ----------------------------

taxonomy_entries = ""

for host, color in color_map.items():

    taxonomy_entries += f"""
    <div style="
        display: flex;
        align-items: center;
        margin-bottom: 30px;
    ">
        <div style="
            width: 80px;
            height: 80px;
            background: {color};
            border: 2px solid black;
            flex-shrink: 0;
            margin-right: 30px;
        "></div>

        <div style="
            font-size: 70px;
            line-height: 1.1;
            white-space: nowrap;
        ">
            {host}
        </div>
    </div>
    """

legend_html = f"""
<div style="
position: fixed;
top: 0px;
right: 250px;
z-index: 9999;

background-color: white;
padding: 30px;

font-family: Arial, sans-serif;

max-width: 600px;
">

<div style="font-weight: bold; font-size: 90px; margin-bottom: 30px;">Taxonomy</div>
{taxonomy_entries}

</div>
"""

# Insert legend into HTML
with open(OUTPUT_HTML, "r", encoding="utf-8") as f:
    html = f.read()

html = html.replace("</body>", legend_html + "\n</body>")

with open(OUTPUT_HTML, "w", encoding="utf-8") as f:
    f.write(html)

print("Legend added to HTML")

print(f"Network saved to {OUTPUT_HTML}")