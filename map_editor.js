// Draws the blocks and stops, lets you add/delete new stops (saved by serve_map.py),
// and recolors blocks live as new stops change their coverage.
// CONFIG is defined by map_stops.py right before this file.
(function () {
  const map = window[CONFIG.map];
  const layers = {};
  for (const [key, name] of Object.entries(CONFIG.layers)) layers[key] = window[name];

  const COLORS = { covered: "blue", uncovered: "orange", stop: "red", newStop: "limegreen" };
  const EARTH_RADIUS_M = 6371000;

  function haversineM(lat1, lng1, lat2, lng2) {
    const toRad = Math.PI / 180;
    const dphi = (lat2 - lat1) * toRad;
    const dlambda = (lng2 - lng1) * toRad;
    const a = Math.sin(dphi / 2) ** 2 + Math.cos(lat1 * toRad) * Math.cos(lat2 * toRad) * Math.sin(dlambda / 2) ** 2;
    return 2 * EARTH_RADIUS_M * Math.asin(Math.sqrt(a));
  }

  const formatNumber = (n) => n.toLocaleString("en-US");
  const formatPercent = (part, total) => `${((100 * part) / total).toFixed(1)}%`;

  // Blocks and official stops share the map's single canvas (stacked canvases would block each
  // other's clicks), so blocks are drawn first. New stops are HTML markers floating above it.

  // Blocks: clicks pass through to the map, so you can add a stop on top of a block
  const blocks = CONFIG.blocks.map(([lat, lng, population, id, officialCovered]) => {
    const marker = L.circleMarker([lat, lng], {
      radius: 2,
      weight: 0,
      fillOpacity: 0.7,
      fillColor: officialCovered ? COLORS.covered : COLORS.uncovered,
    }).bindTooltip(`Block ${id}, population ${population}`);
    (officialCovered ? layers.covered : layers.uncovered).addLayer(marker);
    return { lat, lng, population, officialCovered, covered: officialCovered, marker };
  });

  // Official stops can't be edited; clicking them does nothing
  for (const [lat, lng] of CONFIG.stops) {
    L.circleMarker([lat, lng], {
      radius: 3,
      weight: 0,
      fillOpacity: 0.7,
      fillColor: COLORS.stop,
      bubblingMouseEvents: false,
    })
      .bindTooltip(`Stop ${lat}, ${lng}`)
      .addTo(layers.stops);
  }

  // Summary panel
  const panel = L.control({ position: "bottomleft" });
  panel.onAdd = () => {
    const div = L.DomUtil.create("div");
    div.style.cssText = "background: white; padding: 8px 10px; border-radius: 4px; box-shadow: 0 1px 4px rgba(0,0,0,0.4); font: 13px/1.5 sans-serif;";
    L.DomEvent.disableClickPropagation(div);
    return div;
  };
  panel.addTo(map);
  let notice = "";

  let newStops = [];

  function updateCoverage() {
    const lines = [];
    if (blocks.length) {
      let uncoveredCount = 0;
      let uncoveredPopulation = 0;
      let officialUncoveredPopulation = 0;
      let totalPopulation = 0;
      for (const block of blocks) {
        const covered =
          block.officialCovered ||
          newStops.some((stop) => haversineM(block.lat, block.lng, stop.lat, stop.lng) <= CONFIG.coverageM);
        if (covered !== block.covered) {
          (block.covered ? layers.covered : layers.uncovered).removeLayer(block.marker);
          block.covered = covered;
          block.marker.setStyle({ fillColor: covered ? COLORS.covered : COLORS.uncovered });
          (covered ? layers.covered : layers.uncovered).addLayer(block.marker);
          // Re-adding draws it last, on top of the stops; push it back underneath
          if (map.hasLayer(block.marker)) block.marker.bringToBack();
        }
        totalPopulation += block.population;
        if (!block.officialCovered) officialUncoveredPopulation += block.population;
        if (!covered) {
          uncoveredCount++;
          uncoveredPopulation += block.population;
        }
      }
      lines.push(
        `<b>Blocks farther than ${CONFIG.coverageM} m from every stop</b>`,
        `Blocks: ${formatNumber(uncoveredCount)} of ${formatNumber(blocks.length)} (${formatPercent(uncoveredCount, blocks.length)})`,
        `Population: ${formatNumber(uncoveredPopulation)} of ${formatNumber(totalPopulation)} (${formatPercent(uncoveredPopulation, totalPopulation)})`,
        `New stops: ${newStops.length}, covering ${formatNumber(officialUncoveredPopulation - uncoveredPopulation)} more people`
      );
    } else {
      lines.push(`New stops: ${newStops.length}`);
    }
    if (notice) lines.push(`<span style="color: #b00">${notice}</span>`);
    panel.getContainer().innerHTML = lines.join("<br>");
  }

  async function api(method, path = "", body) {
    const response = await fetch(CONFIG.api + path, {
      method,
      headers: body ? { "Content-Type": "application/json" } : {},
      body: body ? JSON.stringify(body) : undefined,
    });
    if (!response.ok) throw new Error(`${response.status} ${await response.text()}`);
    return response.status === 204 ? null : response.json();
  }

  const newStopIcon = L.divIcon({
    className: "",
    html: `<div style="width: 12px; height: 12px; border-radius: 50%; background: ${COLORS.newStop}; border: 2px solid white; box-shadow: 0 0 2px black;"></div>`,
    iconSize: [16, 16],
    iconAnchor: [8, 8],
  });

  function addNewStopMarker(stop) {
    const entry = { ...stop };
    entry.marker = L.marker([stop.lat, stop.lng], { icon: newStopIcon, bubblingMouseEvents: false })
      .bindTooltip(`New stop ${stop.lat}, ${stop.lng}<br>Click to delete`)
      .on("click", () => deleteNewStop(entry))
      .addTo(layers.newStops);
    newStops.push(entry);
  }

  async function deleteNewStop(entry) {
    if (!confirm(`Delete the new stop at ${entry.lat}, ${entry.lng}?`)) return;
    try {
      await api("DELETE", "/" + encodeURIComponent(entry.id));
    } catch (error) {
      alert(`Could not delete the stop: ${error.message}`);
      return;
    }
    layers.newStops.removeLayer(entry.marker);
    newStops = newStops.filter((s) => s !== entry);
    updateCoverage();
  }

  // Double-click zoom would fire two clicks and ask to add a stop; zoom with the wheel or +/- instead
  map.doubleClickZoom.disable();

  let editable = false;
  map.on("click", async (event) => {
    if (!editable) return;
    const lat = Number(event.latlng.lat.toFixed(6));
    const lng = Number(event.latlng.lng.toFixed(6));
    if (!confirm(`Add a new stop at ${lat}, ${lng}?`)) return;
    try {
      addNewStopMarker(await api("POST", "", { lat, lng }));
    } catch (error) {
      alert(`Could not save the stop: ${error.message}`);
      return;
    }
    updateCoverage();
  });

  updateCoverage();
  api("GET")
    .then((stops) => {
      stops.forEach(addNewStopMarker);
      editable = true;
    })
    .catch(() => {
      notice = "Adding stops is off: open this map with serve_map.py";
    })
    .finally(updateCoverage);
})();
