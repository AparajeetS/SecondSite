/* SecondSite v2.1 — Three.js Real-Time All-Atom 3D Animations + Interactive Data */
(function () {
  "use strict";

  const DATA_3D = window.SECONDSITE_3D || {};
  const BENCHMARKS = window.SECONDSITE_BENCHMARKS || {};
  const CLINICAL = window.SECONDSITE_CLINICAL || {};

  // =========================================================================
  // 1. DEDICATED THREE.JS 3D PROTEIN VIEWER (UNOBSTRUCTED)
  // =========================================================================
  const canvas = document.getElementById("theater-canvas");
  const pinLayer = document.getElementById("pin-layer");

  let renderer, scene, camera, molGroup;
  let currentKey = "tp53_r249s";
  let isRescued = true;
  let isPocketCam = false;
  let isSpinning = true;

  let targetRotY = 0.45, rotY = 0.45;
  let targetRotX = 0.18, rotX = 0.18;
  let targetZoom = 46, currentZoom = 46;
  let targetLook = new THREE.Vector3(0, 0, 0);
  let currentLook = new THREE.Vector3(0, 0, 0);
  let dragging = false, lastX = 0, lastY = 0;

  let activeHandles = null;
  let pinLesion, pinRescue, pinDist;
  let clock = new THREE.Clock();

  function initTheater() {
    if (typeof THREE === "undefined" || !canvas) return;

    renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true, powerPreference: "high-performance" });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.toneMapping = THREE.ACESFilmicToneMapping;
    renderer.toneMappingExposure = 1.18;

    scene = new THREE.Scene();
    scene.fog = new THREE.FogExp2(0x090c10, 0.0085);

    camera = new THREE.PerspectiveCamera(40, 1, 0.1, 300);

    // Clean 3-point molecular studio lighting
    scene.add(new THREE.HemisphereLight(0xdbeafe, 0x0f172a, 0.9));

    const keyLight = new THREE.DirectionalLight(0xffffff, 1.9);
    keyLight.position.set(26, 34, 30);
    scene.add(keyLight);

    const rimLight = new THREE.DirectionalLight(0x38bdf8, 0.95);
    rimLight.position.set(-32, -14, -24);
    scene.add(rimLight);

    const warmFill = new THREE.PointLight(0xff8e6e, 0.55, 100);
    warmFill.position.set(16, -20, 16);
    scene.add(warmFill);

    molGroup = new THREE.Group();
    scene.add(molGroup);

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

    canvas.addEventListener("pointerdown", (e) => {
      dragging = true;
      lastX = e.clientX;
      lastY = e.clientY;
    });
    window.addEventListener("pointermove", (e) => {
      if (!dragging) return;
      targetRotY += (e.clientX - lastX) * 0.008;
      targetRotX = Math.max(-1.25, Math.min(1.25, targetRotX + (e.clientY - lastY) * 0.008));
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
      roughness: 0.22,
      metalness: 0.12,
      clearcoat: 0.7,
      emissive: baseColorHex,
      emissiveIntensity: 0.24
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

    while (molGroup.children.length) {
      molGroup.remove(molGroup.children.pop());
    }

    // 1. Smooth 3D Protein Backbone Ribbon
    const caVecs = item.ca.map((p) => new THREE.Vector3(p[1], p[2], p[3]));
    const curve = new THREE.CatmullRomCurve3(caVecs);
    const segs = Math.min(560, caVecs.length * 4);
    const tubeGeo = new THREE.TubeGeometry(curve, segs, 0.36, 12, false);

    const posAttr = tubeGeo.attributes.position;
    const colors = new Float32Array(posAttr.count * 3);
    const cA = new THREE.Color(0x56707e);
    const cB = new THREE.Color(0x9cb9c9);
    const tmp = new THREE.Color();
    for (let i = 0; i < posAttr.count; i++) {
      const u = i / posAttr.count;
      tmp.copy(cA).lerp(cB, 0.5 + 0.5 * Math.sin(u * Math.PI));
      colors[i * 3] = tmp.r;
      colors[i * 3 + 1] = tmp.g;
      colors[i * 3 + 2] = tmp.b;
    }
    tubeGeo.setAttribute("color", new THREE.BufferAttribute(colors, 3));

    const tubeMat = new THREE.MeshPhysicalMaterial({
      vertexColors: true,
      roughness: 0.34,
      metalness: 0.14,
      clearcoat: 0.35,
      transparent: true,
      opacity: 0.88
    });
    molGroup.add(new THREE.Mesh(tubeGeo, tubeMat));

    // 2. Protected active / metal / interface residues (gold)
    item.guardAtoms.forEach((pack) => {
      molGroup.add(buildAtomGroup(pack, 0xeab308, 0.85).group);
    });

    // 3. Broken primary lesion (red)
    const lesionBuilt = buildAtomGroup(item.lesionAtoms, 0xef5343, 1.18);
    molGroup.add(lesionBuilt.group);

    // 4. Second-site rescue (teal, pivoted around CA for smooth morphing)
    const rescueBuilt = buildAtomGroup(item.rescueAtoms, 0x18b8a8, 1.18);
    const rescuePivot = new THREE.Group();
    const rCA = item.rescueAtoms.atoms.find((a) => a[0] === "CA") || item.rescueAtoms.atoms[0];
    const rOrigin = new THREE.Vector3(rCA[2], rCA[3], rCA[4]);
    rescuePivot.position.copy(rOrigin);
    rescueBuilt.group.position.copy(rOrigin).negate();
    rescuePivot.add(rescueBuilt.group);
    molGroup.add(rescuePivot);

    // 5. Contact arc + streaming energy particles + shockwave rings
    const pA = new THREE.Vector3(...item.contactA);
    const pB = new THREE.Vector3(...item.contactB);
    const mid = new THREE.Vector3().addVectors(pA, pB).multiplyScalar(0.5);
    const outward = mid.clone().normalize().multiplyScalar(Math.min(3.0, pA.distanceTo(pB) * 0.25));
    const arcCurve = new THREE.QuadraticBezierCurve3(pA, mid.clone().add(outward), pB);

    const arcGeo = new THREE.BufferGeometry().setFromPoints(arcCurve.getPoints(36));
    const arcMat = new THREE.LineBasicMaterial({ color: 0x5eead4, transparent: true, opacity: 0.88 });
    molGroup.add(new THREE.Line(arcGeo, arcMat));

    const beadGeo = new THREE.SphereGeometry(0.25, 12, 12);
    const beadMat = new THREE.MeshBasicMaterial({ color: 0x5eead4 });
    const beads = [];
    for (let i = 0; i < 6; i++) {
      const m = new THREE.Mesh(beadGeo, beadMat);
      molGroup.add(m);
      beads.push({ mesh: m, phase: i / 6 });
    }

    const ringGeo = new THREE.TorusGeometry(1.5, 0.065, 12, 48);
    const ringMat = new THREE.MeshBasicMaterial({ color: 0xef5343, transparent: true, opacity: 0.65 });
    const shockRing1 = new THREE.Mesh(ringGeo, ringMat);
    shockRing1.position.copy(pA);
    molGroup.add(shockRing1);

    const shockRing2 = new THREE.Mesh(ringGeo, ringMat.clone());
    shockRing2.position.copy(pA);
    shockRing2.rotation.x = Math.PI / 2;
    molGroup.add(shockRing2);

    let maxR = 12;
    caVecs.forEach((v) => { const r = v.length(); if (r > maxR) maxR = r; });

    activeHandles = {
      item, pA, pB, mid, maxR, arcCurve, arcMat, beads, beadMat,
      shockRing1, shockRing2, rescuePivot,
      rescueMat: rescueBuilt.material,
      morphVal: isRescued ? 1 : 0
    };

    isPocketCam = false;
    document.getElementById("btn-cam-pocket").classList.remove("is-on");
    targetLook.set(0, 0, 0);
    targetZoom = maxR * 2.25;

    updateHUD();
  }

  function updateHUD() {
    if (!activeHandles) return;
    const item = activeHandles.item;
    document.getElementById("hud-protein").textContent = `${item.protein} (${item.uniprot})`;
    document.getElementById("hud-blurb").textContent = item.blurb;

    const st = document.getElementById("hud-status");
    st.textContent = isRescued ? item.rescuedStat : item.brokenStat;
    st.className = "vc-status " + (isRescued ? "rescued" : "broken");

    document.getElementById("btn-state-rescue").classList.toggle("is-rescue", isRescued);
    document.getElementById("btn-state-broken").classList.toggle("is-broken", !isRescued);

    pinLesion.textContent = item.lesion;
    pinRescue.textContent = isRescued ? item.rescue : `${item.rescue.slice(0, -1)} (WT)`;
    pinDist.textContent = `${item.distanceA} Å`;
  }

  function projectToPin(worldVec, el, yOffsetPx) {
    const v = worldVec.clone().project(camera);
    if (v.z > 1) { el.style.opacity = "0"; return; }
    const w = canvas.clientWidth;
    const h = canvas.clientHeight;
    el.style.opacity = "1";
    el.style.left = `${((v.x * 0.5 + 0.5) * w).toFixed(1)}px`;
    el.style.top = `${((-v.y * 0.5 + 0.5) * h + (yOffsetPx || 0)).toFixed(1)}px`;
  }

  function animateTheater() {
    requestAnimationFrame(animateTheater);
    if (!renderer || !scene || !camera || !activeHandles) return;

    const dt = Math.min(clock.getDelta(), 0.05);
    const t = clock.elapsedTime;

    if (isSpinning && !dragging) targetRotY += dt * 0.26;

    rotY += (targetRotY - rotY) * 0.08;
    rotX += (targetRotX - rotX) * 0.08;
    currentZoom += (targetZoom - currentZoom) * 0.07;
    currentLook.lerp(targetLook, 0.07);

    camera.position.set(
      currentLook.x + currentZoom * Math.sin(rotY) * Math.cos(rotX),
      currentLook.y + currentZoom * Math.sin(rotX),
      currentLook.z + currentZoom * Math.cos(rotY) * Math.cos(rotX)
    );
    camera.lookAt(currentLook);

    const goal = isRescued ? 1 : 0;
    activeHandles.morphVal += (goal - activeHandles.morphVal) * 0.08;
    const m = activeHandles.morphVal;

    const mode = activeHandles.item.mode;
    if (mode === "clash_relief") {
      activeHandles.rescuePivot.scale.setScalar(1.38 - 0.56 * m);
    } else if (mode === "electrostatic_mimic") {
      activeHandles.rescuePivot.scale.setScalar(0.78 + 0.36 * m);
    } else {
      activeHandles.rescuePivot.scale.setScalar(0.92 + 0.16 * m);
    }

    const wtCol = new THREE.Color(0x6c7c8c);
    const resCol = new THREE.Color(0x18b8a8);
    activeHandles.rescueMat.color.copy(wtCol).lerp(resCol, m);
    activeHandles.rescueMat.emissive.copy(wtCol).lerp(resCol, m);
    activeHandles.rescueMat.emissiveIntensity = 0.08 + 0.36 * m;

    const pulse = (t * (isRescued ? 0.55 : 1.35)) % 1;
    const ringCol = isRescued ? 0x18b8a8 : 0xef5343;
    activeHandles.shockRing1.scale.setScalar(0.6 + pulse * (isRescued ? 1.5 : 2.9));
    activeHandles.shockRing1.material.color.setHex(ringCol);
    activeHandles.shockRing1.material.opacity = (1 - pulse) * (isRescued ? 0.32 : 0.78);
    activeHandles.shockRing1.lookAt(camera.position);

    const pulse2 = (pulse + 0.5) % 1;
    activeHandles.shockRing2.scale.setScalar(0.6 + pulse2 * (isRescued ? 1.5 : 2.9));
    activeHandles.shockRing2.material.color.setHex(ringCol);
    activeHandles.shockRing2.material.opacity = (1 - pulse2) * (isRescued ? 0.25 : 0.65);

    activeHandles.arcMat.color.setHex(isRescued ? 0x5eead4 : 0xef5343);
    activeHandles.arcMat.opacity = isRescued ? 0.85 : 0.35;
    activeHandles.beadMat.color.setHex(isRescued ? 0x5eead4 : 0xff705c);

    activeHandles.beads.forEach((b) => {
      const u = isRescued ? (b.phase + t * 0.42) % 1 : 1 - ((b.phase + t * 0.65) % 1);
      b.mesh.position.copy(activeHandles.arcCurve.getPoint(u));
      b.mesh.visible = isRescued || mode === "charge_flip";
    });

    renderer.render(scene, camera);

    projectToPin(activeHandles.pA, pinLesion, -18);
    projectToPin(activeHandles.pB, pinRescue, -18);
    projectToPin(activeHandles.arcCurve.getPoint(0.5), pinDist, 18);
  }

  // Controls
  document.querySelectorAll("#protein-dock .v-tab").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#protein-dock .v-tab").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      loadProtein(btn.dataset.key);
    });
  });

  document.getElementById("btn-state-rescue").addEventListener("click", () => { isRescued = true; updateHUD(); });
  document.getElementById("btn-state-broken").addEventListener("click", () => { isRescued = false; updateHUD(); });

  document.getElementById("btn-cam-pocket").addEventListener("click", (e) => {
    if (!activeHandles) return;
    isPocketCam = !isPocketCam;
    e.currentTarget.classList.toggle("is-on", isPocketCam);
    if (isPocketCam) {
      targetLook.copy(activeHandles.mid);
      targetZoom = Math.max(15, activeHandles.pA.distanceTo(activeHandles.pB) * 2.4);
    } else {
      targetLook.set(0, 0, 0);
      targetZoom = activeHandles.maxR * 2.25;
    }
  });

  document.getElementById("btn-toggle-spin").addEventListener("click", (e) => {
    isSpinning = !isSpinning;
    e.currentTarget.textContent = isSpinning ? "Pause Spin" : "Resume Spin";
  });

  // =========================================================================
  // 2. SECOND INTERACTIVE 3D LAB: BACKBONE vs ALL-ATOM SIDECHAINS
  // =========================================================================
  function initCaMiniLab() {
    const cv = document.getElementById("ca-canvas");
    if (typeof THREE === "undefined" || !cv) return;

    const r = new THREE.WebGLRenderer({ canvas: cv, antialias: true });
    r.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    const sc = new THREE.Scene();
    sc.background = new THREE.Color(0x090c10);
    const cam = new THREE.PerspectiveCamera(38, 1, 0.1, 100);

    sc.add(new THREE.HemisphereLight(0xdbeafe, 0x111827, 1.0));
    const dl = new THREE.DirectionalLight(0xffffff, 1.6);
    dl.position.set(12, 16, 14);
    sc.add(dl);

    const root = new THREE.Group();
    sc.add(root);

    const strandMat = new THREE.MeshPhysicalMaterial({ color: 0x627c8a, roughness: 0.35, clearcoat: 0.3 });
    const strandGeo = new THREE.CylinderGeometry(0.28, 0.28, 14, 16);
    strandGeo.rotateZ(Math.PI / 2);

    const s1 = new THREE.Mesh(strandGeo, strandMat); s1.position.set(0, 0, -3.25);
    const s2 = new THREE.Mesh(strandGeo, strandMat); s2.position.set(0, 0, 3.25);
    root.add(s1, s2);

    const caGeo = new THREE.SphereGeometry(0.42, 16, 16);
    const caMat = new THREE.MeshStandardMaterial({ color: 0xe2e8f0 });
    const ca1 = new THREE.Mesh(caGeo, caMat); ca1.position.set(0, 0, -3.25);
    const ca2 = new THREE.Mesh(caGeo, caMat); ca2.position.set(0, 0, 3.25);
    root.add(ca1, ca2);

    const caLine = new THREE.Line(
      new THREE.BufferGeometry().setFromPoints([new THREE.Vector3(0, 0, -3.25), new THREE.Vector3(0, 0, 3.25)]),
      new THREE.LineDashedMaterial({ color: 0x94a3b8, dashSize: 0.35, gapSize: 0.25 })
    );
    caLine.computeLineDistances();
    root.add(caLine);

    const stemGeo = new THREE.CylinderGeometry(0.14, 0.14, 2.0, 12);
    stemGeo.rotateX(Math.PI / 2);

    const scAPivot = new THREE.Group(); scAPivot.position.set(0, 0, -3.25);
    const matA = new THREE.MeshPhysicalMaterial({ color: 0xef5343, roughness: 0.25, clearcoat: 0.6, emissive: 0xef5343, emissiveIntensity: 0.22 });
    const stemA = new THREE.Mesh(stemGeo, matA); stemA.position.set(0, 0, 1.0);
    const headA = new THREE.Mesh(new THREE.SphereGeometry(0.78, 20, 20), matA); headA.position.set(0, 0, 2.0);
    scAPivot.add(stemA, headA);
    root.add(scAPivot);

    const scBPivot = new THREE.Group(); scBPivot.position.set(0, 0, 3.25);
    const matB = new THREE.MeshPhysicalMaterial({ color: 0x18b8a8, roughness: 0.25, clearcoat: 0.6, emissive: 0x18b8a8, emissiveIntensity: 0.22 });
    const stemB = new THREE.Mesh(stemGeo, matB); stemB.position.set(0, 0, -1.0);
    const headB = new THREE.Mesh(new THREE.SphereGeometry(0.72, 20, 20), matB); headB.position.set(0, 0, -2.0);
    scBPivot.add(stemB, headB);
    root.add(scBPivot);

    const contactRing = new THREE.Mesh(
      new THREE.TorusGeometry(1.05, 0.05, 10, 36),
      new THREE.MeshBasicMaterial({ color: 0x5eead4, transparent: true, opacity: 0.85 })
    );
    root.add(contactRing);

    let facing = true, flipAngle = 0;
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
      e.currentTarget.classList.add("is-on");
      document.getElementById("ca-opposite").classList.remove("is-on");
      document.getElementById("ca-dist-readout").textContent = "Backbone: 6.5 Å · Sidechains: 3.64 Å (Real contact)";
      const v = document.getElementById("ca-verdict");
      v.textContent = "Accepted"; v.style.color = "var(--teal)";
    });

    document.getElementById("ca-opposite").addEventListener("click", (e) => {
      facing = false;
      e.currentTarget.classList.add("is-on");
      document.getElementById("ca-facing").classList.remove("is-on");
      document.getElementById("ca-dist-readout").textContent = "Backbone: 6.5 Å (Same!) · Sidechains: 10.4 Å (Pointing away)";
      const v = document.getElementById("ca-verdict");
      v.textContent = "Rejected"; v.style.color = "var(--red)";
    });

    function resizeMini() {
      const w = cv.clientWidth || 520, h = cv.clientHeight || 320;
      r.setSize(w, h, false);
      cam.aspect = w / h;
      cam.updateProjectionMatrix();
    }
    resizeMini();
    window.addEventListener("resize", resizeMini);

    function loop() {
      requestAnimationFrame(loop);
      if (!mDrag) mRotY += 0.0045;
      flipAngle += ((facing ? 0 : Math.PI) - flipAngle) * 0.09;
      scAPivot.rotation.x = flipAngle;
      scBPivot.rotation.x = -flipAngle;
      contactRing.visible = flipAngle < 0.7;
      contactRing.rotation.z += 0.02;

      cam.position.set(
        16.5 * Math.sin(mRotY) * Math.cos(mRotX),
        16.5 * Math.sin(mRotX),
        16.5 * Math.cos(mRotY) * Math.cos(mRotX)
      );
      cam.lookAt(0, 0, 0);
      r.render(sc, cam);
    }
    loop();
  }

  // =========================================================================
  // 3. BENCHMARK BAR CHARTS
  // =========================================================================
  function renderBenchmark(key) {
    const b = BENCHMARKS[key];
    if (!b) return;
    document.getElementById("bench-title").textContent = b.title;
    document.getElementById("bench-sub").textContent = b.subtitle;
    document.getElementById("bench-note").textContent = b.note;

    document.getElementById("bench-bars").innerHTML = b.bars
      .map((row) => {
        const pct = Math.max(row.value > 0 ? 2 : 0, (row.value / b.maxVal) * 100);
        return `
          <div class="bar-row">
            <div class="bar-name">${row.label}<span class="bar-sub">${row.detail}</span></div>
            <div class="bar-track"><div class="bar-fill ${row.kind}" style="width:${pct.toFixed(1)}%"></div></div>
            <div class="bar-val">${row.value.toFixed(1)}%</div>
          </div>
        `;
      })
      .join("");
  }

  document.querySelectorAll("#bench-tabs .tab-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#bench-tabs .tab-btn").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      renderBenchmark(btn.dataset.bench);
    });
  });

  // =========================================================================
  // 4. CLINICAL & EVOLUTION TABLES (WITH JUMP-TO-3D)
  // =========================================================================
  function jumpTo3D(proteinKey) {
    if (!DATA_3D[proteinKey]) return;
    document.querySelectorAll("#protein-dock .v-tab").forEach((b) => {
      b.classList.toggle("active", b.dataset.key === proteinKey);
    });
    loadProtein(proteinKey);
    window.scrollTo({ top: 0, behavior: "smooth" });
  }

  function renderClinical(tab) {
    const box = document.getElementById("clin-content");
    if (tab === "cpds") {
      box.innerHTML = `
        <div class="table-wrap">
          <table class="dt">
            <thead>
              <tr>
                <th>Human Disease Mutation</th>
                <th>GRCh38</th>
                <th>Animal Carrying It</th>
                <th>Co-Fixed Rescue</th>
                <th>Distance</th>
                <th>Carriers vs WT</th>
                <th>FDR q</th>
                <th>Track 2 Rank</th>
                <th></th>
              </tr>
            </thead>
            <tbody>
              ${CLINICAL.cpds
                .map((r) => {
                  const jk = r.gene === "SOD1" && r.variant === "E101K" ? "sod1_e101k" : null;
                  return `
                    <tr>
                      <td><strong>${r.gene} ${r.variant}</strong> (${r.disease})</td>
                      <td class="mono" style="font-size:12px">${r.coord}</td>
                      <td style="font-style:italic">${r.species}</td>
                      <td class="mono" style="color:var(--teal);font-weight:600">${r.rescue}</td>
                      <td class="mono">${r.dist.toFixed(2)} Å</td>
                      <td class="mono">${r.carriers}</td>
                      <td class="mono"><strong>${r.qVal}</strong></td>
                      <td class="mono">${r.rank} (${r.pct})</td>
                      <td>${jk ? `<button class="jump-btn" data-jump="${jk}">View 3D ↑</button>` : ""}</td>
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
        <div class="table-wrap">
          <table class="dt">
            <thead>
              <tr><th>Cancer Hotspot</th><th>Pairs</th><th>Combined Median</th><th>BH-FDR q</th><th>Key Finding</th><th></th></tr>
            </thead>
            <tbody>
              ${CLINICAL.tp53
                .map((r) => {
                  const jk = r.hotspot === "R249S" ? "tp53_r249s" : null;
                  return `
                    <tr>
                      <td class="mono" style="color:var(--red);font-weight:600">${r.hotspot}</td>
                      <td class="mono">${r.pairs}</td>
                      <td class="mono"><strong>${r.medianPct.toFixed(1)}%</strong></td>
                      <td class="mono">${r.qVal}</td>
                      <td>${r.highlight}</td>
                      <td>${jk ? `<button class="jump-btn" data-jump="${jk}">View 3D ↑</button>` : ""}</td>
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
        <div class="table-wrap">
          <table class="dt">
            <thead>
              <tr><th>Protein</th><th>Primary Allele</th><th>Pool</th><th>Combined Median</th><th>BH-FDR q</th><th>Key Finding</th><th></th></tr>
            </thead>
            <tbody>
              ${CLINICAL.amr
                .map((r) => {
                  const jk = r.allele === "G238S" ? "tem1_g238s" : null;
                  return `
                    <tr>
                      <td><strong>${r.system}</strong></td>
                      <td class="mono" style="color:var(--red);font-weight:600">${r.allele}</td>
                      <td class="mono">${r.pool}</td>
                      <td class="mono"><strong>${r.medianPct.toFixed(1)}%</strong></td>
                      <td class="mono">${r.qVal}</td>
                      <td>${r.note}</td>
                      <td>${jk ? `<button class="jump-btn" data-jump="${jk}">View 3D ↑</button>` : ""}</td>
                    </tr>
                  `;
                })
                .join("")}
            </tbody>
          </table>
        </div>
      `;
    }

    box.querySelectorAll(".jump-btn").forEach((btn) => {
      btn.addEventListener("click", () => jumpTo3D(btn.dataset.jump));
    });
  }

  document.querySelectorAll("#clin-tabs .tab-btn").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#clin-tabs .tab-btn").forEach((b) => b.classList.remove("active"));
      btn.classList.add("active");
      renderClinical(btn.dataset.clin);
    });
  });

  // =========================================================================
  // 5. CODE TABS
  // =========================================================================
  const CODE_SNIPPETS = {
    cli: `python -m pip install -e ".[test]"

# Find second-site rescues directly from a UniProt ID
python -m secondsite design \\
  --uniprot P04637 \\
  --mutation R249S \\
  --track specific \\
  --report-out results/tp53_R249S.html

# Run all 47 automated tests
python -m pytest -q`,
    sdk: `from secondsite import design_rescues, make_design_report

result = design_rescues(
    mutation="R249S",
    uniprot_id="P04637",     # fetches AlphaFold 3D + UniProt guardrails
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
  document.querySelectorAll("#code-tabs .code-tab").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll("#code-tabs .code-tab").forEach((b) => b.classList.remove("active"));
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

  initTheater();
  initCaMiniLab();
  renderBenchmark("gb1_mutual_harm");
  renderClinical("cpds");
  renderCode("cli");
})();
