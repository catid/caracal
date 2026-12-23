// Exercise the raw wasm32 C API independently of the JS detector wrapper.
// Structs passed by value use an indirect argument in the wasm32 ABI.
import assert from 'node:assert/strict';

export async function testGeometry(binary) {
  const {instance: {exports: api}} = await WebAssembly.instantiate(binary, {});
  let top = Number(api.__heap_base.value);
  api.memory.grow(12);
  const view = new DataView(api.memory.buffer);
  function alloc(size) {
    const start = top;
    top += 8 * Math.ceil(size / 8);
    assert.ok(top <= view.byteLength);
    return start;
  }
  const int = (p, n) => view.setInt32(p, n, true);
  const get = p => view.getFloat64(p, true);
  const put = (p, a) => a.forEach((x, j) => view.setFloat64(p + 8*j, x, true));
  const near = (a, b) => assert.ok(Math.abs(a - b) < 1e-6, a + ' != ' + b);

  const n = 9;
  const bytes = api.caracal_calibration_workspace_size(n);
  const ws = alloc(8);
  int(ws, alloc(bytes));
  int(ws + 4, bytes);
  const left = alloc(n*8), right = alloc(n*8);
  const calibration = alloc(320), stereo = alloc(440), hand = alloc(408);
  const robot = alloc(n*96), board = alloc(n*96);
  const marker = alloc(120), pose = alloc(416);
  const {sin, cos} = Math;

  // Perfect pinhole observations of a moving 5 by 5 grid. A robot
  // reporting the inverse board pose has identity eye-in-hand transform.
  for (let f = 0; f < n; f++) {
    const a = .38*cos(f), b = .4*sin(.7*f);
    const R = [cos(a), sin(a)*sin(b), sin(a)*cos(b),
               0, cos(b), -sin(b),
               -sin(a), cos(a)*sin(b), cos(a)*cos(b)];
    const t = [.06*sin(f), .04*cos(f), .5+.03*cos(f)];
    put(board + 96*f, [...R, ...t]);
    const transpose = R.map((_, j) => R[3*(j%3) + Math.floor(j/3)]);
    const inverse = t.map((_, j) => -t.reduce((s, q, i) => s + q*R[3*i+j], 0));
    put(robot + 96*f, [...transpose, ...inverse]);
    for (const eye of [left, right]) {
      const points = alloc(25*32);
      int(eye + 8*f, points);
      int(eye + 8*f + 4, 25);
      for (let j = 0; j < 25; j++) {
        const x = .035*(j%5-2), y = .035*(Math.floor(j/5)-2);
        const [u, v, z] = t.map((q, k) => q + R[3*k]*x + R[3*k+1]*y);
        const imageX = 319.5 + 540*(u - (eye === left ? 0 : .065))/z;
        put(points + 32*j, [x, y, imageX, 239.5 + 545*v/z]);
      }
    }
  }
  // The camera is the leading member of the calibration record.
  assert.equal(api.caracal_calibrate(0, 640, 480, left, n, ws, calibration, 0), 0);
  near(get(calibration + 16), 540);
  near(get(calibration + 24), 545);
  near(get(calibration + 96), 0);
  assert.equal(api.caracal_calibrate_stereo(
    calibration, calibration, left, right, n, ws, stereo, 0), 0);
  near(get(stereo + 120), .065);
  near(get(stereo + 96), 0);
  assert.equal(api.caracal_calibrate_hand_eye(0, robot, board, n, ws, hand), 0);
  near(get(hand), 1);
  near(get(hand + 96), 0);
  near(get(hand + 104), 0);

  int(marker, 195);
  int(marker + 4, 2);
  put(marker + 8, [.16, 1,0,0, 0,1,0, 0,0,1, 0,0,0]);
  int(marker + 112, view.getInt32(left, true));
  int(marker + 116, 25);
  assert.equal(api.caracal_localize_rig(calibration, ws, marker, 1, 0, pose), 0);
  near(get(pose + 88), .53);
  near(get(pose + 96), 0);
  assert.equal(api.caracal_estimate_pose(calibration, ws, left, 0, pose), 0);
  near(get(pose + 88), .53);
  near(get(pose + 96), 0);
  console.log('PASS wasm32 calibration, stereo, hand-eye, rig and plane pose');
}
