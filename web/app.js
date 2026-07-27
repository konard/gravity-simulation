import init, { WasmSimulation } from "./pkg/gravity_simulation.js";

const canvas = document.querySelector("#simulation-canvas");
const context = canvas.getContext("2d", { alpha: true });
const loadingState = document.querySelector("#loading-state");
const pauseButton = document.querySelector("#pause-button");
const resetButton = document.querySelector("#reset-button");
const bodyCountInput = document.querySelector("#body-count");
const orderInput = document.querySelector("#expansion-order");
const thetaInput = document.querySelector("#theta");
const speedInput = document.querySelector("#speed");

let simulation;
let masses;
let paused = false;
let previousFrame = performance.now();
let smoothedFps = 60;
let resetTimer;

function pseudoRandom(seed) {
  let state = seed >>> 0;
  return () => {
    state += 0x6d2b79f5;
    let value = state;
    value = Math.imul(value ^ (value >>> 15), value | 1);
    value ^= value + Math.imul(value ^ (value >>> 7), value | 61);
    return ((value ^ (value >>> 14)) >>> 0) / 4294967296;
  };
}

function makeGalaxy(count) {
  const random = pseudoRandom(0xf33d1e);
  const positions = new Float64Array(count * 2);
  const velocities = new Float64Array(count * 2);
  const bodyMasses = new Float64Array(count);
  const centralMass = 34;
  const gravity = 0.22;

  positions[0] = 0;
  positions[1] = 0;
  bodyMasses[0] = centralMass;

  for (let index = 1; index < count; index += 1) {
    const fraction = index / count;
    const radius = 0.22 + 2.65 * Math.sqrt(fraction);
    const angle = index * 2.399963 + (random() - 0.5) * 0.22;
    const wobble = 1 + (random() - 0.5) * 0.12;
    const x = Math.cos(angle) * radius * wobble;
    const y = Math.sin(angle) * radius * wobble * 0.72;
    const mass = 0.035 + random() * 0.07;
    const enclosedDiskMass = index * 0.052;
    const orbitalSpeed = Math.sqrt(gravity * (centralMass + enclosedDiskMass));

    positions[index * 2] = x;
    positions[index * 2 + 1] = y;
    velocities[index * 2] = (-Math.sin(angle) * orbitalSpeed) / 1.25;
    velocities[index * 2 + 1] = Math.cos(angle) * orbitalSpeed;
    bodyMasses[index] = mass;
  }

  return { positions, velocities, masses: bodyMasses };
}

function resetSimulation() {
  const count = Number(bodyCountInput.value);
  const order = Number(orderInput.value);
  const theta = Number(thetaInput.value) / 100;
  const galaxy = makeGalaxy(count);

  simulation = new WasmSimulation(
    galaxy.positions,
    galaxy.velocities,
    galaxy.masses,
    0.0015,
    0.22,
    0.018,
    theta,
    order,
    12,
  );
  masses = galaxy.masses;
  context.clearRect(0, 0, canvas.width, canvas.height);
  document.querySelector("#hero-body-count").textContent = count.toLocaleString();
  updateTelemetry();
}

function resizeCanvas() {
  const bounds = canvas.getBoundingClientRect();
  const pixelRatio = Math.min(window.devicePixelRatio || 1, 2);
  canvas.width = Math.max(1, Math.floor(bounds.width * pixelRatio));
  canvas.height = Math.max(1, Math.floor(bounds.height * pixelRatio));
}

function render() {
  const positions = simulation.positions();
  const width = canvas.width;
  const height = canvas.height;
  const scale = Math.min(width, height) / 7.6;
  const centerX = width * 0.5;
  const centerY = height * 0.5;
  const pixelRatio = Math.min(window.devicePixelRatio || 1, 2);

  context.fillStyle = paused ? "rgba(7, 9, 7, 0.2)" : "rgba(7, 9, 7, 0.13)";
  context.fillRect(0, 0, width, height);
  context.globalCompositeOperation = "lighter";

  for (let index = 1; index < masses.length; index += 1) {
    const x = centerX + positions[index * 2] * scale;
    const y = centerY - positions[index * 2 + 1] * scale;
    const radius = (0.65 + masses[index] * 4.2) * pixelRatio;

    if (x < -10 || x > width + 10 || y < -10 || y > height + 10) {
      continue;
    }

    context.fillStyle =
      index % 17 === 0 ? "rgba(255, 122, 61, 0.82)" : "rgba(201, 255, 70, 0.66)";
    context.beginPath();
    context.arc(x, y, radius, 0, Math.PI * 2);
    context.fill();
  }

  const coreX = centerX + positions[0] * scale;
  const coreY = centerY - positions[1] * scale;
  const glow = context.createRadialGradient(coreX, coreY, 0, coreX, coreY, 18 * pixelRatio);
  glow.addColorStop(0, "rgba(237, 236, 229, 0.95)");
  glow.addColorStop(0.12, "rgba(201, 255, 70, 0.95)");
  glow.addColorStop(1, "rgba(201, 255, 70, 0)");
  context.fillStyle = glow;
  context.beginPath();
  context.arc(coreX, coreY, 18 * pixelRatio, 0, Math.PI * 2);
  context.fill();
  context.globalCompositeOperation = "source-over";
}

function updateTelemetry() {
  const direct = simulation.direct_interactions();
  const count = simulation.body_count();
  const allPairs = count * (count - 1);
  const avoided = allPairs === 0 ? 0 : 1 - direct / allPairs;

  document.querySelector("#direct-pairs").textContent = direct.toLocaleString();
  document.querySelector("#multipole-pairs").textContent =
    simulation.multipole_interactions().toLocaleString();
  document.querySelector("#node-count").textContent =
    `${simulation.node_count().toLocaleString()} / d${simulation.tree_depth()}`;
  document.querySelector("#work-reduction").textContent =
    `${Math.max(0, avoided * 100).toFixed(1)}%`;
}

function animate(timestamp) {
  const elapsed = Math.max(1, timestamp - previousFrame);
  previousFrame = timestamp;
  smoothedFps = smoothedFps * 0.92 + (1000 / elapsed) * 0.08;
  document.querySelector("#hero-fps").textContent = Math.round(smoothedFps);

  if (!paused) {
    simulation.step(Number(speedInput.value));
    if (Math.floor(timestamp / 250) !== Math.floor((timestamp - elapsed) / 250)) {
      updateTelemetry();
    }
  }
  render();
  requestAnimationFrame(animate);
}

function updateRange(input, output, formatter) {
  const progress = ((input.value - input.min) / (input.max - input.min)) * 100;
  input.style.background = `linear-gradient(90deg, var(--acid) ${progress}%, #353a35 ${progress}%)`;
  output.textContent = formatter(input.value);
}

function queueReset() {
  window.clearTimeout(resetTimer);
  resetTimer = window.setTimeout(resetSimulation, 120);
}

pauseButton.addEventListener("click", () => {
  paused = !paused;
  pauseButton.innerHTML = paused ? "<span>▶</span> Resume" : "<span>Ⅱ</span> Pause";
  document.querySelector("#run-state").innerHTML = paused
    ? "<i></i> PAUSED"
    : "<i></i> RUNNING";
});
resetButton.addEventListener("click", resetSimulation);
bodyCountInput.addEventListener("change", resetSimulation);
orderInput.addEventListener("input", () => {
  updateRange(orderInput, document.querySelector("#order-output"), (value) => value);
  queueReset();
});
thetaInput.addEventListener("input", () => {
  updateRange(thetaInput, document.querySelector("#theta-output"), (value) =>
    (Number(value) / 100).toFixed(2),
  );
  queueReset();
});
speedInput.addEventListener("input", () => {
  updateRange(speedInput, document.querySelector("#speed-output"), (value) => `${value}×`);
});
window.addEventListener("resize", resizeCanvas);

try {
  await init();
  resizeCanvas();
  resetSimulation();
  loadingState.classList.add("hidden");
  requestAnimationFrame(animate);
} catch (error) {
  loadingState.textContent = `WebAssembly failed to start: ${error}`;
  loadingState.style.color = "#ff7a3d";
  throw error;
}
