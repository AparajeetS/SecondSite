/* SecondSite v2.1 — Three.js Real-Time All-Atom 3D Molecular Theater + Interactive Lab */
(function () {
  "use strict";

  const DATA_3D = window.SECONDSITE_3D || {};
  const BENCHMARKS = window.SECONDSITE_BENCHMARKS || {};
  const CLINICAL = window.SECONDSITE_CLINICAL || {};

  // =========================================================================
  // 1. FULL-BLEED THREE.JS 3D PROTEIN THEATER
  // =========================================================================
  const canvas = document.getElementById("theater-canvas");
  const pinLayer = document.getElementById("pin-layer");

  let renderer, scene, camera, molGroup;
  let currentKey = "tp53_r249s";
  let isRescued = true;
  let isPocketCam = false;
  let isSpinning = true;

  // Orbital camera state with smooth damping
  let targetRotY = 0.45, rotY = 0.45;
  let targetRotX = 0.18, rotX = 0.18;
  let targetZoom = 46, currentZoom = 46;
  let targetLook = new THREE.Vector3(0, 0, 0);
  let currentLook = new THREE.Vector3(0, 0, 0);
  let dragging = false, lastX = 0, lastY = 0;

  // Active animated molecular handles
  let activeHandles = null;
  let pinLesion, pinRescue, pinDist;
  let clock = new THREE.Clock();

  function initTheater() {
    if (typeof THREE === "undefined" || !canvas) return;

    renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true, powerPreference: "high-performance" });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.toneMapping = THREE.ACESFilmicToneMapping;
    renderer.toneMappingExposure = 1.15;

    scene = new THREE.Scene();
    scene.fog = new THREE.FogExp2(0x070a0d, 0.0095);

    camera = new THREE.PerspectiveCamera(40, 1, 0.1, 300);

    // Dramatic cryo-EM / studio 3-point lighting
    const hemi = new THREE.HemisphereLight(0xcfe4ee, 0x101820, 0.85);
    scene.add(hemi);

    const keyLight = new THREE.DirectionalLight(0xffffff, 1.85);
    keyLight.position.set(28, 36, 32);
    scene.add(keyLight);

    const rimLight = new THREE.DirectionalLight(0x38bdf8, 0.95);
    rimLight.position.set(-34, -14, -26);
    scene.add(rimLight);

    const warmFill = new THREE.PointLight(0xff8e6e, 0.65, 110);
    warmFill.position.set(18, -22, 16);
    scene.add(warmFill);

    // Subtle ambient solvent dust particles for depth parallax
    const dustGeo = new THREE.BufferGeometry();
    const dustCount = 240;
    const dustPos = new Float32Array(dustCount * 3);
    for (let i = 0; i < dustCount; i++) {
      dustPos[i * 3] = (Math.random() - 0.5) * 110;
      dustPos[i * 3 + 1] = (Math.random() - 0.5) * 80;
      dustPos[i * 3 + 2] = (Math.random() - 0.5) * 90;
    }
    dustGeo.setAttribute("position", new THREE.BufferAttribute(dustPos, 3));
    const dustMat = new THREE.PointsMaterial({
      color: 0x7ba1b0,
      size: 0.28,
      transparent: true,
      opacity: 0.28
    });
    scene.add(new THREE.Points(dustGeo, dustMat));

    molGroup = new THREE.Group();
    scene.add(molGroup);

    // Create HUD pins
    pinLesion = document.createElement("div");
    pinLesion.className = "mol-pin lesion";
    pinRescue = document.createElement("div");
    pinRescue.className = "mol-pin rescue";
    pinDist = document.createElement("div");
    pinDist.className = "mol-pin dist";
    pinLayer.appendChild(pinLesion);
    pinLayer.appendChild(pinRescue);
    pinLayer.appendChild(pinDist);

    resizeTheater();
    window.addEventListener("resize", resizeTheater);

    // Smooth pointer orbit + wheel zoom
    canvas.addEventListener("pointerdown", (e) => {
      dragging = true;
      lastX = e.clientX;
      lastY = e.clientY;
    });
    window.addEventListener("pointermove", (e) => {
      if (!dragging) return;
      targetRotY += (e.clientX - lastX) * 0.007;
      targetRotX = Math.max(-1.25, Math.min(1.25, targetRotX + (e.clientY - lastY) * 0.007));
      lastX = e.clientX;
      lastY = e.clientY;
    });
    window.addEventListener("pointerup", () => { dragging = false; });
    canvas.addEventListener("wheel", (e) => {
      e.preventDefault();
      targetZoom = Math.max(14, Math.min(82, targetZoom + e.deltaY * 0.028));
    }, { passive: false });

    loadProtein(currentKey);
    animateTheater();
  }

  function resizeTheater() {
    if (!renderer || !camera) return;
    const rect = canvas.parentElement.getBoundingClientRect();
    renderer.setSize(rect.width, rect.height, false);
    camera.aspect = rect.width / rect.height;
    camera.updateProjectionMatrix();
  }

  function buildAtomGroup(pack, baseColorHex, radiusScale) {
    const g = new THREE.Group();
    const atomMat = new THREE.MeshPhysicalMaterial({
      color: baseColorHex,
      roughness: 0.24,
      metalness: 0.12,
      clearcoat: 0.65,
      emissive: baseColorHex,
      emissiveIntensity: 0.22
    });
    const bondMat = new THREE.MeshStandardMaterial({
      color: baseColorHex,
      roughness: 0.35,
      metalness: 0.15
    });

    const sphereGeo = new THREE.SphereGeometry(0.42 * radiusScale, 18, 18);
    const cylGeo = new THREE.CylinderGeometry(0.14 * radiusScale, 0.14 * radiusScale, 1, 10);
    const up = new THREE.Vector3(0, 1, 0);

    const pts = pack.atoms.map((a) => new THREE.Vector3(a[2], a[3], a[4]));
    pts.forEach((p, idx) => {
      const m = new THREE.Mesh(sphereGeo, atomMat);
      m.position.copy(p);
      // Slightly larger sphere for heteroatoms (N, O, S)
      const el = pack.atoms[idx][1];
      if (el === "N" || el === "O" || el === "S") m.scale.setScalar(1.16);
      g.add(m);
    });

    pack.bonds.forEach(([i, j]) => {
      const a = pts[i], b = pts[j];
      const dir = new THREE.Vector3().subVectors(b, a);
      const len = dir.length();
      const cyl = new THREE.Mesh(cylGeo, bondMat);
      cyl.position.copy(a).addScaledVector(dir, 0.5);
      cyl.scale.set(1, len, 1);
      cyl.quaternion.setFromUnitVectors(up, dir.normalize());
      g.add(cyl);
    });

    return { group: g, material: atomMat };
  }

  function loadProtein(key) {
    const item = DATA_3D[key];
    if (!item || !molGroup) return;
    currentKey = key;

    // Clear previous geometry
    while (molGroup.children.length) {
      const child = molGroup.children.pop();
      molGroup.remove(child);
    }

    // 1. Smooth 3D Backbone Ribbon Tube (from real Cα coordinates)
    const caVecs = item.ca.map((p) => new THREE.Vector3(p[1], p[2], p[3]));
    const curve = new THREE.CatmullRomCurve3(caVecs);
    const segs = Math.min(600, caVecs.length * 4);
    const tubeGeo = new THREE.TubeGeometry(curve, segs, 0.36, 12, false);

    // Subtle vertex coloring along chain + glowing backbone highlight near lesion/rescue
    const posAttr = tubeGeo.attributes.position;
    const colors = new Float32Array(posAttr.count * 3);
    const cA = new THREE.Color(0x526b78);
    const cB = new THREE.Color(0x9cb8c7);
    const tmp = new THREE.Color();
    for (let i = 0; i < posAttr.count; i++) {
      const t = i / posAttr.count;
      tmp.copy(cA).lerp(cB, 0.5 + 0.5 * Math.sin(t * Math.PI));
      colors[i * 3] = tmp.r;
      colors[i * 3 + 1] = tmp.g;
      colors[i * 3 + 2] = tmp.b;
    }
    tubeGeo.setAttribute("color", new THREE.BufferAttribute(colors, 3));

    const tubeMat = new THREE.MeshPhysicalMaterial({
      vertexColors: true,
      roughness: 0.36,
      metalness: 0.14,
      clearcoat: 0.35,
      transparent: true,
      opacity: 0.86
    });
    const ribbonMesh = new THREE.Mesh(tubeGeo, tubeMat);
    molGroup.add(ribbonMesh);

    // 2. Guarded functional / active / Zn2+ / interface residues (brushed gold)
    item.guardAtoms.forEach((pack) => {
      const built = buildAtomGroup(pack, 0xd99726, 0.85);
      molGroup.add(built.group);
    });

    // 3. Primary Lesion all-atom sidechain (vermilion)
    const lesionBuilt = buildAtomGroup(item.lesionAtoms, 0xe54834, 1.15);
    molGroup.add(lesionBuilt.group);

    // 4. Second-Site Rescue all-atom sidechain (viridian teal)
    const rescueBuilt = buildAtomGroup(item.rescueAtoms, 0x10a396, 1.15);
    // Anchor rescue group around its CA atom so we can morph/scale it cleanly during animations!
    const rescuePivot = new THREE.Group();
    const rCA = item.rescueAtoms.atoms.find((a) => a[0] === "CA") || item.rescueAtoms.atoms[0];
    const rOrigin = new THREE.Vector3(rCA[2], rCA[3], rCA[4]);
    rescuePivot.position.copy(rOrigin);
    rescueBuilt.group.position.copy(rOrigin).negate();
    rescuePivot.add(rescueBuilt.group);
    molGroup.add(rescuePivot);

    // 5. Exact closest-contact vectors & animated 3D energy arc + stress wave rings
    const pA = new THREE.Vector3(...item.contactA);
    const pB = new THREE.Vector3(...item.contactB);
    const mid = new THREE.Vector3().addVectors(pA, pB).multiplyScalar(0.5);
    const outward = mid.clone().normalize().multiplyScalar(Math.min(3.0, pA.distanceTo(pB) * 0.25));
    const arcCurve = new THREE.QuadraticBezierCurve3(pA, mid.clone().add(outward), pB);

    // Glowing arc line
    const arcPts = arcCurve.getPoints(36);
    const arcGeo = new THREE.BufferGeometry().setFromPoints(arcPts);
    const arcMat = new THREE.LineBasicMaterial({ color: 0x5eead4, transparent: true, opacity: 0.85 });
    const arcLine = new THREE.Line(arcGeo, arcMat);
    molGroup.add(arcLine);

    // Streaming energy beads along the 3D rescue arc
    const beadGeo = new THREE.SphereGeometry(0.24, 12, 12);
    const beadMat = new THREE.MeshBasicMaterial({ color: 0x5eead4 });
    const beads = [];
    for (let i = 0; i < 6; i++) {
      const m = new THREE.Mesh(beadGeo, beadMat);
      molGroup.add(m);
      beads.push({ mesh: m, phase: i / 6 });
    }

    // Pulsing 3D stress / stabilization shockwave rings centered on the lesion pocket
    const ringGeo = new THREE.TorusGeometry(1.5, 0.06, 12, 48);
    const ringMat = new THREE.MeshBasicMaterial({ color: 0xe54834, transparent: true, opacity: 0.65 });
    const shockRing1 = new THREE.Mesh(ringGeo, ringMat);
    shockRing1.position.copy(pA);
    molGroup.add(shockRing1);

    const shockRing2 = new THREE.Mesh(ringGeo, ringMat.clone());
    shockRing2.position.copy(pA);
    shockRing2.rotation.x = Math.PI / 2;
    molGroup.add(shockRing2);

    // Compute bounding radius so every protein frames perfectly
    let maxR = 12;
    caVecs.forEach((v) => { const r = v.length(); if (r > maxR) maxR = r; });

    activeHandles = {
      item,
      pA,
      pB,
      mid,
      maxR,
      arcCurve,
      arcLine,
      arcMat,
      beads,
      beadMat,
      shockRing1,
      shockRing2,
      rescuePivot,
      rescueMat: rescueBuilt.material,
      lesionMat: lesionBuilt.material,
      morphVal: isRescued ? 1 : 0
    };

    // Update camera target
    isPocketCam = false;
    document.getElementById("btn-cam-pocket").classList.remove("active-cam");
    targetLook.set(0, 0, 0);
    targetZoom = maxR * 2.35;

    updateHUD();
  }

  function updateHUD() {
    if (!activeHandles) return;
    const item = activeHandles.item;
    document.getElementById("hud-protein").textContent = item.protein;
    document.getElementById("hud-uniprot").textContent = item.uniprot;
    document.getElementById("hud-blurb").textContent = item.blurb;

    const st = document.getElementById("hud-status");
    st.textContent = isRescued ? item.rescuedStat : item.brokenStat;
    st.className = "hud-status-line " + (isRescued ? "is-rescued" : "is-broken");

    document.getElementById("btn-state-rescue").classList.toggle("active-rescue", isRescued);
    document.getElementById("btn-state-broken").classList.toggle("active-broken", !isRescued);

    pinLesion.textContent = item.lesion;
    pinRescue.textContent = isRescued ? item.rescue : `${item.rescue.slice(0, -1)} (WT)`;
    pinDist.textContent = `${item.distanceA} Å`;
  }

  function projectToPin(worldVec, el, yOffsetPx) {
    const v = worldVec.clone().project(camera);
    if (v.z > 1) {
      el.style.opacity = "0";
      return;
    }
    const w = canvas.clientWidth;
    const h = canvas.clientHeight;
    const x = (v.x * 0.5 + 0.5) * w;
    const y = (-v.y * 0.5 + 0.5) * h + (yOffsetPx || 0);
    el.style.opacity = "1";
    el.style.left = `${x.toFixed(1)}px`;
    el.style.top = `${y.toFixed(1)}px`;
  }

  function animateTheater() {
    requestAnimationFrame(animateTheater);
    if (!renderer || !scene || !camera || !activeHandles) return;

    const dt = Math.min(clock.getDelta(), 0.05);
    const t = clock.elapsedTime;

    if (isSpinning && !dragging) {
      targetRotY += dt * 0.24;
    }

    // Smooth camera damping
    rotY += (targetRotY - rotY) * 0.08;
    rotX += (targetRotX - rotX) * 0.08;
    currentZoom += (targetZoom - currentZoom) * 0.07;
    currentLook.lerp(targetLook, 0.07);

    // Position camera spherically around currentLook (shifted slightly right so left HUD has breathing room)
    const camX = currentLook.x + currentZoom * Math.sin(rotY) * Math.cos(rotX);
    const camY = currentLook.y + currentZoom * Math.sin(rotX);
    const camZ = currentLook.z + currentZoom * Math.cos(rotY) * Math.cos(rotX);
    camera.position.set(camX, camY, camZ);
    camera.lookAt(currentLook);

    // Smooth morph between Broken (0) and Rescued (1)
    const goal = isRescued ? 1 : 0;
    activeHandles.morphVal += (goal - activeHandles.morphVal) * 0.08;
    const m = activeHandles.morphVal;

    // Animate rescue sidechain scale & color based on biophysical mechanism
    const mode = activeHandles.item.mode;
    if (mode === "clash_relief") {
      // Bulky Val54 shrinks smoothly to compact Gly54 (-80 Å³) when rescued!
      const s = 1.38 - 0.56 * m;
      activeHandles.rescuePivot.scale.setScalar(s);
    } else if (mode === "electrostatic_mimic") {
      // H168R swings/extends into the pocket when rescued
      const s = 0.78 + 0.36 * m;
      activeHandles.rescuePivot.scale.setScalar(s);
    } else {
      const s = 0.92 + 0.16 * m;
      activeHandles.rescuePivot.scale.setScalar(s);
    }

    // Color shift on rescue sidechain: neutral slate when broken/WT -> glowing viridian when rescued
    const wtCol = new THREE.Color(0x6e8490);
    const resCol = new THREE.Color(0x10a396);
    activeHandles.rescueMat.color.copy(wtCol).lerp(resCol, m);
    activeHandles.rescueMat.emissive.copy(wtCol).lerp(resCol, m);
    activeHandles.rescueMat.emissiveIntensity = 0.08 + 0.35 * m;

    // Stress shockwave rings: violent red pulse when broken, calm teal halo when rescued
    const pulse = (t * (isRescued ? 0.55 : 1.35)) % 1;
    const ringScale = 0.6 + pulse * (isRescued ? 1.5 : 2.9);
    const ringOpacity = (1 - pulse) * (isRescued ? 0.32 : 0.78);
    const ringCol = isRescued ? 0x10a396 : 0xe54834;

    activeHandles.shockRing1.scale.setScalar(ringScale);
    activeHandles.shockRing1.material.color.setHex(ringCol);
    activeHandles.shockRing1.material.opacity = ringOpacity;
    activeHandles.shockRing1.lookAt(camera.position);

    const pulse2 = (pulse + 0.5) % 1;
    activeHandles.shockRing2.scale.setScalar(0.6 + pulse2 * (isRescued ? 1.5 : 2.9));
    activeHandles.shockRing2.material.color.setHex(ringCol);
    activeHandles.shockRing2.material.opacity = (1 - pulse2) * (isRescued ? 0.25 : 0.65);

    // Streaming energy beads along 3D contact arc
    activeHandles.arcMat.color.setHex(isRescued ? 0x5eead4 : 0xe54834);
    activeHandles.arcMat.opacity = isRescued ? 0.85 : 0.35;
    activeHandles.beadMat.color.setHex(isRescued ? 0x5eead4 : 0xff705c);

    activeHandles.beads.forEach((b) => {
      const u = isRescued
        ? (b.phase + t * 0.42) % 1
        : (1 - ((b.phase + t * 0.65) % 1));
      const pt = activeHandles.arcCurve.getPoint(u);
      b.mesh.position.copy(pt);
      b.mesh.visible = isRescued || mode === "charge_flip";
    });

    renderer.render(scene, camera);

    // Project 3D coordinates to floating crisp HUD pins (spaced cleanly to avoid overlap)
    projectToPin(activeHandles.pA, pinLesion, -18);
    projectToPin(activeHandles.pB, pinRescue, -18);
    projectToPin(activeHandles.arcCurve.getPoint(0.5), pinDist, 18);
  }

  // Theater UI controls
  document.querySelectorAll("#protein-dock .dock-item").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#protein-dock .dock-item").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      loadProtein(btn.dataset.key);
    });
  });

  document.getElementById("btn-state-rescue").addEventListener("click", () => {
    isRescued = true;
    updateHUD();
  });

  document.getElementById("btn-state-broken").addEventListener("click", () => {
    isRescued = false;
    updateHUD();
  });

  document.getElementById("btn-cam-pocket").addEventListener("click", (e) => {
    if (!activeHandles) return;
    isPocketCam = !isPocketCam;
    e.currentTarget.classList.toggle("active-cam", isPocketCam);
    if (isPocketCam) {
      targetLook.copy(activeHandles.mid);
      targetZoom = Math.max(15, activeHandles.pA.distanceTo(activeHandles.pB) * 2.4);
    } else {
      targetLook.set(0, 0, 0);
      targetZoom = activeHandles.maxR * 2.35;
    }
  });

  document.getElementById("btn-toggle-spin").addEventListener("click", (e) => {
    isSpinning = !isSpinning;
    e.currentTarget.textContent = isSpinning ? "Pause Spin" : "Resume Spin";
  });

  // =========================================================================
  // 2. SECOND INTERACTIVE 3D MINI-LAB: Cα BLINDNESS VS ALL-ATOM SIDECHAINS
  // =========================================================================
  function initCaMiniLab() {
    const cv = document.getElementById("ca-canvas");
    if (typeof THREE === "undefined" || !cv) return;

    const r = new THREE.WebGLRenderer({ canvas: cv, antialias: true });
    r.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    const sc = new THREE.Scene();
    sc.background = new THREE.Color(0x0a0f13);
    const cam = new THREE.PerspectiveCamera(38, 1, 0.1, 100);

    sc.add(new THREE.HemisphereLight(0xdbeafe, 0x111827, 1.0));
    const dl = new THREE.DirectionalLight(0xffffff, 1.6);
    dl.position.set(12, 16, 14);
    sc.add(dl);

    const root = new THREE.Group();
    sc.add(root);

    // Two antiparallel beta-strands separated by 6.5 Å (Cα–Cα)
    const strandMat = new THREE.MeshPhysicalMaterial({ color: 0x627c8a, roughness: 0.35, clearcoat: 0.3 });
    const strandGeo = new THREE.CylinderGeometry(0.28, 0.28, 14, 16);
    strandGeo.rotateZ(Math.PI / 2);

    const s1 = new THREE.Mesh(strandGeo, strandMat);
    s1.position.set(0, 0, -3.25);
    const s2 = new THREE.Mesh(strandGeo, strandMat);
    s2.position.set(0, 0, 3.25);
    root.add(s1, s2);

    // Cα spheres
    const caGeo = new THREE.SphereGeometry(0.42, 16, 16);
    const caMat = new THREE.MeshStandardMaterial({ color: 0xe2e8f0 });
    const ca1 = new THREE.Mesh(caGeo, caMat); ca1.position.set(0, 0, -3.25);
    const ca2 = new THREE.Mesh(caGeo, caMat); ca2.position.set(0, 0, 3.25);
    root.add(ca1, ca2);

    // Dashed Cα-Cα line (ALWAYS 6.5 Å!)
    const caLineGeo = new THREE.BufferGeometry().setFromPoints([
      new THREE.Vector3(0, 0, -3.25),
      new THREE.Vector3(0, 0, 3.25)
    ]);
    const caLine = new THREE.Line(
      caLineGeo,
      new THREE.LineDashedMaterial({ color: 0x94a3b8, dashSize: 0.35, gapSize: 0.25 })
    );
    caLine.computeLineDistances();
    root.add(caLine);

    // Sidechain A (lesion, pivots around ca1)
    const scAPivot = new THREE.Group();
    scAPivot.position.set(0, 0, -3.25);
    const stemGeo = new THREE.CylinderGeometry(0.14, 0.14, 2.0, 12);
    stemGeo.rotateX(Math.PI / 2);
    const matA = new THREE.MeshPhysicalMaterial({ color: 0xe54834, roughness: 0.25, clearcoat: 0.6, emissive: 0xe54834, emissiveIntensity: 0.2 });
    const stemA = new THREE.Mesh(stemGeo, matA); stemA.position.set(0, 0, 1.0);
    const headA = new THREE.Mesh(new THREE.SphereGeometry(0.78, 20, 20), matA); headA.position.set(0, 0, 2.0);
    scAPivot.add(stemA, headA);
    root.add(scAPivot);

    // Sidechain B (rescue partner, pivots around ca2)
    const scBPivot = new THREE.Group();
    scBPivot.position.set(0, 0, 3.25);
    const matB = new THREE.MeshPhysicalMaterial({ color: 0x10a396, roughness: 0.25, clearcoat: 0.6, emissive: 0x10a396, emissiveIntensity: 0.2 });
    const stemB = new THREE.Mesh(stemGeo, matB); stemB.position.set(0, 0, -1.0);
    const headB = new THREE.Mesh(new THREE.SphereGeometry(0.72, 20, 20), matB); headB.position.set(0, 0, -2.0);
    scBPivot.add(stemB, headB);
    root.add(scBPivot);

    // Contact glow ring in middle
    const contactRing = new THREE.Mesh(
      new THREE.TorusGeometry(1.05, 0.05, 10, 36),
      new THREE.MeshBasicMaterial({ color: 0x5eead4, transparent: true, opacity: 0.85 })
    );
    root.add(contactRing);

    let facing = true;
    let flipAngle = 0;
    let mRotY = 0.65, mRotX = 0.42, mDrag = false, lx = 0, ly = 0;

    cv.addEventListener("pointerdown", (e) => { mDrag = true; lx = e.clientX; ly = e.clientY; });
    window.addEventListener("pointermove", (e) => {
      if (!mDrag) return;
      mRotY += (e.clientX - lx) * 0.01;
      mRotX = Math.max(-1.1, Math.min(1.1, mRotX + (e.clientY - ly) * 0.01));
      lx = e.clientX; ly = e.clientY;
    });
    window.addEventListener("pointerup", () => { mDrag = false; });

    document.getElementById("ca-facing").addEventListener("click", (e) => {
      facing = true;
      e.currentTarget.classList.add("active");
      document.getElementById("ca-opposite").classList.remove("active");
      document.getElementById("ca-dist-readout").textContent = "Cα–Cα: 6.5 Å · Sidechain d_sc: 3.64 Å → REAL POCKET CONTACT";
      const v = document.getElementById("ca-verdict");
      v.textContent = "Accepted by Track 2";
      v.style.color = "#5eead4";
    });

    document.getElementById("ca-opposite").addEventListener("click", (e) => {
      facing = false;
      e.currentTarget.classList.add("active");
      document.getElementById("ca-facing").classList.remove("active");
      document.getElementById("ca-dist-readout").textContent = "Cα–Cα: 6.5 Å (IDENTICAL!) · Sidechain d_sc: 10.4 Å → OPPOSITE FACES";
      const v = document.getElementById("ca-verdict");
      v.textContent = "Rejected by not_opposing()";
      v.style.color = "#ff8a7a";
    });

    function resizeMini() {
      const w = cv.clientWidth || 520;
      const h = cv.clientHeight || 330;
      r.setSize(w, h, false);
      cam.aspect = w / h;
      cam.updateProjectionMatrix();
    }
    resizeMini();
    window.addEventListener("resize", resizeMini);

    function loop() {
      requestAnimationFrame(loop);
      if (!mDrag) mRotY += 0.0045;
      const targetFlip = facing ? 0 : Math.PI;
      flipAngle += (targetFlip - flipAngle) * 0.09;
      scAPivot.rotation.x = flipAngle;
      scBPivot.rotation.x = -flipAngle;
      contactRing.visible = flipAngle < 0.7;
      contactRing.rotation.z += 0.02;

      const dist = 16.5;
      cam.position.set(
        dist * Math.sin(mRotY) * Math.cos(mRotX),
        dist * Math.sin(mRotX),
        dist * Math.cos(mRotY) * Math.cos(mRotX)
      );
      cam.lookAt(0, 0, 0);
      r.render(sc, cam);
    }
    loop();
  }

  // =========================================================================
  // 3. BENCHMARK LOLLIPOP FIGURE
  // =========================================================================
  function renderBenchmark(key) {
    const b = BENCHMARKS[key];
    if (!b) return;
    document.getElementById("bench-title").textContent = b.title;
    document.getElementById("bench-sub").textContent = b.subtitle;
    document.getElementById("bench-note").textContent = b.note;

    const list = document.getElementById("bench-bars");
    list.innerHTML = b.bars
      .map((row) => {
        const pct = Math.max(row.value > 0 ? 1.5 : 0, (row.value / b.maxVal) * 100);
        return `
          <div class="lolli-row">
            <div class="lolli-name">
              ${row.label}
              <span class="lolli-sub">${row.detail}</span>
            </div>
            <div class="lolli-track">
              <div class="lolli-axis"></div>
              <div class="lolli-stem ${row.kind}" style="width:${pct.toFixed(1)}%"></div>
              <div class="lolli-dot ${row.kind}"></div>
            </div>
            <div class="lolli-val">${row.value.toFixed(1)}%</div>
          </div>
        `;
      })
      .join("");
  }

  document.querySelectorAll("#bench-tabs .tab-line").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#bench-tabs .tab-line").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      renderBenchmark(btn.dataset.bench);
    });
  });

  // =========================================================================
  // 4. CLINICAL & EVOLUTIONARY LEDGER (WITH DIRECT JUMP-TO-3D LINKS)
  // =========================================================================
  function jumpTo3D(proteinKey) {
    if (!DATA_3D[proteinKey]) return;
    document.querySelectorAll("#protein-dock .dock-item").forEach((b) => {
      b.classList.toggle("active", b.dataset.key === proteinKey);
    });
    loadProtein(proteinKey);
    window.scrollTo({ top: 0, behavior: "smooth" });
  }

  function renderClinical(tab) {
    const box = document.getElementById("clin-content");
    if (tab === "cpds") {
      box.innerHTML = `
        <div class="ledger-wrap">
          <table class="ledger">
            <thead>
              <tr>
                <th>Gene · Variant</th>
                <th>GRCh38</th>
                <th>Vertebrate Ortholog</th>
                <th>Co-Fixed Rescue</th>
                <th>d_sc</th>
                <th>Carriers vs WT</th>
                <th>FDR q</th>
                <th>Track 2 Rank</th>
                <th></th>
              </tr>
            </thead>
            <tbody>
              ${CLINICAL.cpds
                .map((r) => {
                  const jumpKey = r.gene === "SOD1" && r.variant === "E101K" ? "sod1_e101k" : null;
                  return `
                    <tr>
                      <td><strong>${r.gene} ${r.variant}</strong> <span style="color:var(--ink-3);font-size:12px">(${r.disease})</span></td>
                      <td class="mono" style="font-size:12px">${r.coord}</td>
                      <td style="font-style:italic">${r.species}</td>
                      <td class="mono" style="font-weight:600;color:var(--rescue)">${r.rescue}</td>
                      <td class="mono">${r.dist.toFixed(2)} Å</td>
                      <td class="mono">${r.carriers}</td>
                      <td class="mono"><strong>${r.qVal}</strong></td>
                      <td class="mono">${r.rank} (${r.pct})</td>
                      <td>${jumpKey ? `<button class="jump-3d" data-jump="${jumpKey}">View 3D ↑</button>` : ""}</td>
                    </tr>
                  `;
                })
                .join("")}
            </tbody>
          </table>
        </div>
      `;
    } else if (tab === "tp53") {
      box.innerHTML = `
        <div class="ledger-wrap">
          <table class="ledger">
            <thead>
              <tr>
                <th>Hotspot</th>
                <th>Pairs</th>
                <th>Combined Median</th>
                <th>BH-FDR q</th>
                <th>Mechanistic Finding</th>
                <th></th>
              </tr>
            </thead>
            <tbody>
              ${CLINICAL.tp53
                .map((r) => {
                  const jumpKey = r.hotspot === "R249S" ? "tp53_r249s" : null;
                  return `
                    <tr>
                      <td class="mono" style="font-weight:600;color:var(--lesion)">${r.hotspot}</td>
                      <td class="mono">${r.pairs}</td>
                      <td class="mono"><strong>${r.medianPct.toFixed(2)}%</strong></td>
                      <td class="mono">${r.qVal}</td>
                      <td>${r.highlight}</td>
                      <td>${jumpKey ? `<button class="jump-3d" data-jump="${jumpKey}">View 3D ↑</button>` : ""}</td>
                    </tr>
                  `;
                })
                .join("")}
            </tbody>
          </table>
        </div>
      `;
    } else {
      box.innerHTML = `
        <div class="ledger-wrap">
          <table class="ledger">
            <thead>
              <tr>
                <th>System</th>
                <th>Allele</th>
                <th>Pool</th>
                <th>Combined Median</th>
                <th>BH-FDR q</th>
                <th>Highlight</th>
                <th></th>
              </tr>
            </thead>
            <tbody>
              ${CLINICAL.amr
                .map((r) => {
                  const jumpKey = r.allele === "G238S" ? "tem1_g238s" : null;
                  return `
                    <tr>
                      <td><strong>${r.system}</strong></td>
                      <td class="mono" style="font-weight:600;color:var(--lesion)">${r.allele}</td>
                      <td class="mono">${r.pool}</td>
                      <td class="mono"><strong>${r.medianPct.toFixed(2)}%</strong></td>
                      <td class="mono">${r.qVal}</td>
                      <td>${r.note}</td>
                      <td>${jumpKey ? `<button class="jump-3d" data-jump="${jumpKey}">View 3D ↑</button>` : ""}</td>
                    </tr>
                  `;
                })
                .join("")}
            </tbody>
          </table>
        </div>
      `;
    }

    box.querySelectorAll(".jump-3d").forEach((btn) => {
      btn.addEventListener("click", () => jumpTo3D(btn.dataset.jump));
    });
  }

  document.querySelectorAll("#clin-tabs .tab-line").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#clin-tabs .tab-line").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      renderClinical(btn.dataset.clin);
    });
  });

  // =========================================================================
  // 5. CLI / SDK / SERVER TABS
  // =========================================================================
  const CODE_SNIPPETS = {
    cli: `python -m pip install -e ".[test]"

# Zero-shot rescue design directly from a UniProt ID
python -m secondsite design \\
  --uniprot P04637 \\
  --mutation R249S \\
  --track specific \\
  --report-out results/tp53_R249S.html

# Verify all 47 automated tests
python -m pytest -q`,
    sdk: `from secondsite import design_rescues, make_design_report

result = design_rescues(
    mutation="R249S",
    uniprot_id="P04637",     # auto-fetches AlphaFold 3D + UniProt guardrails
    auto_guardrails=True,
)
print(result.top_specific(5)[["mutation_b", "mechanism", "min_heavy_distance_A"]])
make_design_report(result, "tp53_R249S_report.html")`,
    gui: `# Launch the interactive local 3D Web App
python -m secondsite serve --port 8765`
  };

  let activeCode = "cli";
  function renderCode(k) {
    activeCode = k;
    document.getElementById("code-block").textContent = CODE_SNIPPETS[k];
  }

  document.querySelectorAll("#code-tabs .term-tab").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#code-tabs .term-tab").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      renderCode(btn.dataset.code);
    });
  });

  document.getElementById("copy-code").addEventListener("click", (e) => {
    const b = e.currentTarget;
    navigator.clipboard?.writeText(CODE_SNIPPETS[activeCode]).then(() => {
      b.textContent = "Copied";
      setTimeout(() => { b.textContent = "Copy"; }, 1300);
    });
  });

  // Boot everything
  initTheater();
  initCaMiniLab();
  renderBenchmark("gb1_mutual_harm");
  renderClinical("cpds");
  renderCode("cli");
})();
