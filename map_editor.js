// Draws the blocks, stops and zones, lets you add/delete new stops (saved by serve_map.py),
// and recolors blocks live as new stops change their coverage. Zones are built in Python,
// so they only change when the map is rebuilt.
// CONFIG is defined by map_stops.py right before this file.
(function () {
  const map = window[CONFIG.map];
  const layers = {};
  for (const [key, name] of Object.entries(CONFIG.layers)) layers[key] = window[name];

  const COLORS = {
    covered: "blue",
    uncovered: "orange",
    stop: "red",
    zone: "purple",
    newStop: "limegreen",
    tndp: "darkgreen",
    candidate: "gold",
    dropped: "crimson",
    edge: "teal",
    noEdges: "gray",
    cutOff: "black",
  };
  const EARTH_RADIUS_M = 6371000;
  const M_PER_DEGREE = (Math.PI / 180) * EARTH_RADIUS_M;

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
  const blocks = CONFIG.blocks.map(([lat, lng, population, id, officialCovered, tndpZone, walkM]) => {
    const tndp = tndpZone === null || tndpZone === undefined ? "" : `<br>TNDP zone ${tndpZone}, ${formatNumber(walkM)} m walk to its nearest stop`;
    const marker = L.circleMarker([lat, lng], {
      radius: 2,
      weight: 0,
      fillOpacity: 0.7,
      fillColor: officialCovered ? COLORS.covered : COLORS.uncovered,
    }).bindTooltip(`Block ${id}, population ${population}${tndp}`);
    (officialCovered ? layers.covered : layers.uncovered).addLayer(marker);
    return { lat, lng, population, officialCovered, covered: officialCovered, marker };
  });

  // Graph edges between zone medoids, drawn right above the blocks. Each is a line with an
  // arrowhead at its middle, shifted a little to the right of travel so the two directions
  // between a pair of zones don't overlap when zoomed in
  const zoneById = new Map(CONFIG.zones.map((zone) => [zone[2], zone]));
  function arrow(from, to) {
    // Local flat coordinates in meters, x east and y north of `from`
    const metersPerDegreeLng = M_PER_DEGREE * Math.cos((from[0] * Math.PI) / 180);
    const at = (x, y) => [from[0] + y / M_PER_DEGREE, from[1] + x / metersPerDegreeLng];
    const dx = (to[1] - from[1]) * metersPerDegreeLng;
    const dy = (to[0] - from[0]) * M_PER_DEGREE;
    const length = Math.hypot(dx, dy);
    const [ux, uy] = [dx / length, dy / length];
    const [rx, ry] = [uy, -ux]; // right of travel
    const offset = Math.min(12, 0.08 * length);
    const head = Math.min(35, 0.3 * length);
    const [tipX, tipY] = [dx / 2 + rx * offset + (ux * head) / 2, dy / 2 + ry * offset + (uy * head) / 2];
    const wing = (side) => at(tipX - ux * head + side * rx * head * 0.5, tipY - uy * head + side * ry * head * 0.5);
    return [
      [at(rx * offset, ry * offset), at(dx + rx * offset, dy + ry * offset)],
      [wing(1), at(tipX, tipY), wing(-1)],
    ];
  }
  const inDegree = new Map();
  const outDegree = new Map();
  for (const [from, to, distanceM, routeCount] of CONFIG.edges) {
    const [fromZone, toZone] = [zoneById.get(from), zoneById.get(to)];
    outDegree.set(from, (outDegree.get(from) || 0) + 1);
    inDegree.set(to, (inDegree.get(to) || 0) + 1);
    // Clicks bubble to the map, so you can still add a stop on top of an edge
    L.polyline(arrow(fromZone, toZone), {
      color: COLORS.edge,
      weight: Math.min(6, 1 + Math.log2(routeCount)),
      opacity: 0.8,
    })
      .bindTooltip(`Zone ${from} → zone ${to}: ${formatNumber(distanceM)} m (mean), used by ${routeCount} route(s)`)
      .addTo(layers.graphEdges);
  }

  // TNDP links between neighbouring zones (straight lines here; their times follow the streets),
  // drawn right above the route graph. Clicks bubble to the map
  const tndp = CONFIG.tndp;
  const tndpZoneById = new Map(tndp ? tndp.zones.map((zone) => [zone[2], zone]) : []);
  // reason is why the link was dropped (also kept on links put back), or null
  function tndpLink([a, b, minutes, streetM, straightM, reason], style, layer, putBack) {
    const [za, zb] = [tndpZoneById.get(a), tndpZoneById.get(b)];
    const street = streetM === null ? "no street path" : `${formatNumber(streetM)} m by street`;
    const note = !reason ? "" : putBack ? `<br>Put back to join its group to the rest (dropped for: ${reason})` : `<br>Dropped: ${reason}`;
    L.polyline(
      [
        [za[0], za[1]],
        [zb[0], zb[1]],
      ],
      style
    )
      .bindTooltip(`TNDP zones ${a} - ${b}: ${minutes} min by bus, ${street}, ${formatNumber(straightM)} m straight${note}`)
      .addTo(layer);
  }
  if (tndp) {
    for (const link of tndp.links) {
      tndpLink(link, { color: COLORS.tndp, weight: 2, opacity: 0.8, dashArray: link[5] ? "6 4" : null }, layers.tndpLinks, true);
    }
    for (const link of tndp.dropped) {
      tndpLink(link, { color: COLORS.dropped, weight: 2, opacity: 0.8, dashArray: "4 4" }, layers.tndpDropped, false);
    }
  }

  // Zone membership: a line from every stop location to its zone's medoid, drawn under the
  // stops. Not interactive, so clicks pass through to the map
  const zoneOfLocation = new Map();
  for (const [lat, lng, id, , , members] of CONFIG.zones) {
    for (const [memberLat, memberLng] of members) {
      zoneOfLocation.set(`${memberLat},${memberLng}`, id);
      if (memberLat === lat && memberLng === lng) continue;
      L.polyline(
        [
          [memberLat, memberLng],
          [lat, lng],
        ],
        { color: COLORS.zone, weight: 1.5, opacity: 0.8, interactive: false }
      ).addTo(layers.zoneLinks);
    }
  }
  function zoneLabel(lat, lng) {
    const zone = zoneOfLocation.get(`${lat},${lng}`);
    return zone === undefined ? "not in a zone yet (rebuild the map)" : `zone ${zone}`;
  }

  // Official stops can't be edited; clicking them does nothing
  for (const [lat, lng] of CONFIG.stops) {
    L.circleMarker([lat, lng], {
      radius: 3,
      weight: 0,
      fillOpacity: 0.7,
      fillColor: COLORS.stop,
      bubblingMouseEvents: false,
    })
      .bindTooltip(`Stop ${lat}, ${lng}, ${zoneLabel(lat, lng)}`)
      .addTo(layers.stops);
  }

  // Zones: a ring at each zone's medoid, drawn above the stops
  for (const [lat, lng, id, population, diameterM, members] of CONFIG.zones) {
    const locationCount = members.length;
    const demand = population === null ? "" : `, population ${formatNumber(population)}`;
    L.circleMarker([lat, lng], {
      radius: 7,
      color: COLORS.zone,
      weight: 2,
      fillOpacity: 0,
      bubblingMouseEvents: false,
    })
      .bindTooltip(`Zone ${id}: ${locationCount} stop location(s), ${diameterM} m across${demand}`)
      .addTo(layers.zones);
  }

  // TNDP zones (rings) and the candidate nodes for uncovered blocks (gold dots), above the zones
  if (tndp) {
    for (const [lat, lng, id, kind, population, meanWalkM, groupPopulation] of tndp.zones) {
      const walk = meanWalkM === null ? "" : `, mean walk ${formatNumber(meanWalkM)} m`;
      const text = `TNDP zone ${id} (${kind.replace("_", "-")}): population ${formatNumber(population)}${walk}`;
      L.circleMarker([lat, lng], { radius: 9, color: COLORS.tndp, weight: 2, fillOpacity: 0, bubblingMouseEvents: false })
        .bindTooltip(text)
        .addTo(layers.tndpZones);
      if (kind !== "candidate") continue;
      L.circleMarker([lat, lng], { radius: 6, color: "black", weight: 1, fillColor: COLORS.candidate, fillOpacity: 1, bubblingMouseEvents: false })
        .bindTooltip(`Candidate node, ${text}<br>Its group of uncovered blocks: ${formatNumber(groupPopulation)} people`)
        .addTo(layers.tndpCandidates);
    }
  }

  // Coarse zones: every block again, coloured by its coarse zone; the coarse graph's edges
  // between medoids; and the medoids as squares
  const coarse = CONFIG.coarse;
  if (coarse) {
    const coarseById = new Map(coarse.zones.map((zone) => [zone[2], zone]));
    CONFIG.blocks.forEach(([lat, lng, population], i) => {
      const zone = coarseById.get(coarse.blockZone[i]);
      L.circleMarker([lat, lng], { radius: 2.5, weight: 0, fillOpacity: 0.85, fillColor: zone[8], interactive: false }).addTo(layers.coarseBlocks);
    });
    for (const [a, b, minutes, fineLinks] of coarse.edges) {
      const [za, zb] = [coarseById.get(a), coarseById.get(b)];
      L.polyline(
        [
          [za[0], za[1]],
          [zb[0], zb[1]],
        ],
        { color: "black", weight: 1.5, opacity: 0.7 }
      )
        .bindTooltip(`Coarse zones ${a} - ${b}: ${minutes} min between medoids, ${fineLinks} fine link(s)`)
        .addTo(layers.coarseEdges);
    }
    for (const [lat, lng, id, district, population, fineZones, walkMin, farMin, colour] of coarse.zones) {
      const walk = walkMin === null ? "" : `, mean walk ${walkMin} min`;
      L.marker([lat, lng], {
        icon: L.divIcon({
          className: "",
          html: `<div style="width: 12px; height: 12px; background: ${colour}; border: 2px solid black;"></div>`,
          iconSize: [16, 16],
          iconAnchor: [8, 8],
        }),
        bubblingMouseEvents: false,
      })
        .bindTooltip(
          `Coarse zone ${id} (district ${district}): population ${formatNumber(population)}, ${fineZones} fine zone(s)${walk}; farthest fine zone ${farMin} min from the medoid`
        )
        .addTo(layers.coarseZones);
    }
    // Access walk: the minutes slope adds to each block's walk (Tobler - flat)
    if (coarse.blockWalk) {
      const slopeColour = (extra) =>
        extra < -0.5 ? "#2166ac" : extra < 0.5 ? "#bbbbbb" : extra < 1 ? "#fdae61" : extra < 2 ? "#f46d43" : extra < 5 ? "#d73027" : "#67001f";
      CONFIG.blocks.forEach(([lat, lng, population], i) => {
        const [flat, tobler] = coarse.blockWalk[i];
        const extra = tobler - flat;
        L.circleMarker([lat, lng], { radius: 2.5, weight: 0, fillOpacity: 0.9, fillColor: slopeColour(extra) })
          .bindTooltip(`Walk to a stop: flat ${flat} min, with slope ${tobler} min (${extra >= 0 ? "+" : ""}${extra.toFixed(1)}); population ${population}`)
          .addTo(layers.slope);
      });
    }
  }

  // Graph problem zones: a wider ring around zones the graph can't fully connect
  function problemRing(id, color, text) {
    const [lat, lng] = zoneById.get(id);
    L.circleMarker([lat, lng], { radius: 11, color, weight: 3, fillOpacity: 0, bubblingMouseEvents: false })
      .bindTooltip(`Zone ${id}: ${text}`)
      .addTo(layers.graphProblems);
  }
  for (const id of CONFIG.noEdgeZones) problemRing(id, COLORS.noEdges, "no edges (only new stops, which are on no route)");
  for (const id of CONFIG.cutOffZones) {
    const reason = !outDegree.get(id)
      ? "dead end, no route leaves it"
      : !inDegree.get(id)
        ? "no route arrives at it"
        : "can't get back to the main group";
    problemRing(id, COLORS.cutOff, `not strongly connected: ${reason}`);
  }

  // Switching a layer back on in the layer list draws it on top of everything. Restore the
  // order: blocks at the bottom, then the layers listed here from bottom to top
  const stackOrder = ["coarseBlocks", "slope", "graphEdges", "tndpLinks", "tndpDropped", "coarseEdges", "zoneLinks", "stops", "zones", "tndpZones", "tndpCandidates", "graphProblems"];
  map.on("overlayadd", (event) => {
    const added = Object.keys(layers).find((key) => layers[key] === event.layer);
    if (added === "covered" || added === "uncovered") {
      layers[added].eachLayer((marker) => marker.bringToBack());
      return;
    }
    if (!stackOrder.includes(added)) return; // new stops are HTML markers, always above the canvas
    for (const key of stackOrder.slice(stackOrder.indexOf(added) + 1)) {
      if (layers[key] && map.hasLayer(layers[key])) layers[key].eachLayer((layer) => layer.bringToFront());
    }
  });
  const zoneNewStopIds = [...CONFIG.zoneNewStopIds].sort().join(",");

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

  // Figures from build_stops.py; they only change when the map is rebuilt
  function buildSummaryLines() {
    const s = CONFIG.summary;
    if (s.zones === undefined) return [];
    const lines = [
      `<b>Network (when the map was built)</b>`,
      `Stops: ${formatNumber(s.officialStops)} official (${formatNumber(s.officialLocations)} locations) + ${formatNumber(s.newStops)} new`,
      `Zones: ${formatNumber(s.zones)}, at most ${s.maxDiameterM} m across (median ${s.medianZoneDiameterM} m, largest ${s.largestZoneDiameterM} m)`,
      `Stop locations per zone: median ${s.medianLocationsPerZone}, max ${s.maxLocationsPerZone}`,
    ];
    if (s.assignedPopulation !== undefined) {
      lines.push(
        `Population assigned to zones: ${formatNumber(s.assignedPopulation)} of ${formatNumber(s.totalPopulation)} (${formatPercent(s.assignedPopulation, s.totalPopulation)})`,
        `Population per zone: median ${formatNumber(s.medianZonePopulation)}, max ${formatNumber(s.maxZonePopulation)}; ${formatNumber(s.zonesWithoutPopulation)} zones with none`
      );
    }
    if (s.graphEdges !== undefined) {
      lines.push(
        `Graph: ${formatNumber(s.graphEdges)} directed edges (median ${formatNumber(s.medianEdgeM)} m, longest ${formatNumber(s.longestEdgeM)} m); ${formatNumber(s.zonesWithoutEdges)} zones with no edges`,
        `Largest strongly connected group: ${formatNumber(s.largestStronglyConnected)} of ${formatNumber(s.zones)} zones`
      );
    }
    if (s.tndpZones !== undefined) {
      const total = s.totalPopulation;
      const t = s.tndpLinkTimeMin;
      lines.push(
        `<b>TNDP on the street network</b> (existing routes at the ${s.speedProfile} PMUS speed ${s.busSpeedKmh} km/h; network ${s.networkBusKmh} km/h)`,
        `Uncovered population, walking (${s.walkNetwork === "walk" ? "pedestrian network" : "drivable streets"}): ${formatNumber(s.uncoveredWalkOfficial)} official only; ${formatNumber(s.uncoveredWalkRule)} + ${formatNumber(s.stopsRule)} candidates (chosen by walking); ${formatNumber(s.uncoveredWalkHandPlaced)} + ${formatNumber(s.stopsHandPlaced)} hand-placed`,
        `Uncovered population, straight line: ${formatNumber(s.uncoveredOfficial)} official only; ${formatNumber(s.uncoveredRule)} + candidates; ${formatNumber(s.uncoveredHandPlaced)} + hand-placed`,
        `Zones: ${formatNumber(s.tndpZones)} (${formatNumber(s.tndpCandidateZones)} candidates); within ${CONFIG.coverageM} m walk: ${formatPercent(s.tndpPopulationWithinWalk, s.tndpPopulation)} of people; mean walk ${s.tndpWalkMeanM} m`,
        `Links: ${formatNumber(s.tndpLinks)} (${formatNumber(s.tndpDropped)} dropped for detour or length, ${s.tndpReinstated} put back); ${s.tndpComponents} component(s); bus time median ${t.p50} min, max ${t.p100} min`,
        ...(s.nCoarse === undefined
          ? []
          : [
              `<b>Coarse zones</b> (N_COARSE=${s.nCoarse}): ${s.coarseZones} zones, population median ${formatNumber(s.coarsePopulation.median)} (min ${formatNumber(s.coarsePopulation.min)}, max ${formatNumber(s.coarsePopulation.max)}); ${s.coarseEdges} edges, ${s.coarseComponents} component(s); routes median ${s.coarseRouteLength.median} coarse zones`,
            ]),
        `Existing routes: ${formatNumber(s.routeSegmentsWithoutLink)} of ${formatNumber(s.routeSegments)} zone pairs with no direct link; ${s.routesExpanded} of ${s.routeDirections} routes expanded; ${s.bouncesTrimmed} filling bounces trimmed; ${s.routesRevisitingOnPath} still revisit a zone`
      );
    }
    const box = s.metroBox ? `NW ${s.metroBox[0].join(", ")} / SE ${s.metroBox[1].join(", ")}` : "none";
    lines.push(`Coverage distance: ${CONFIG.coverageM} m; metro box: ${box}`);
    return lines;
  }
  const summaryLines = buildSummaryLines();
  const divider = `<div style="border-top: 1px solid #ccc; margin: 4px 0;"></div>`;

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
        `<b>Coverage now (updates live)</b>`,
        `Blocks farther than ${CONFIG.coverageM} m from every stop:`,
        `Blocks: ${formatNumber(uncoveredCount)} of ${formatNumber(blocks.length)} (${formatPercent(uncoveredCount, blocks.length)})`,
        `Population: ${formatNumber(uncoveredPopulation)} of ${formatNumber(totalPopulation)} (${formatPercent(uncoveredPopulation, totalPopulation)})`,
        `New stops: ${newStops.length}, covering ${formatNumber(officialUncoveredPopulation - uncoveredPopulation)} more people`
      );
    } else {
      lines.push(`New stops: ${newStops.length}`);
    }
    if (editable && newStops.map((s) => s.id).sort().join(",") !== zoneNewStopIds) {
      lines.push(`<span style="color: #b00">Zones are out of date with the new stops: rebuild the map</span>`);
    }
    if (notice) lines.push(`<span style="color: #b00">${notice}</span>`);
    const sections = summaryLines.length ? [summaryLines.join("<br>"), lines.join("<br>")] : [lines.join("<br>")];
    panel.getContainer().innerHTML = sections.join(divider);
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
      .bindTooltip(`New stop ${stop.lat}, ${stop.lng}, ${zoneLabel(stop.lat, stop.lng)}<br>Click to delete`)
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
