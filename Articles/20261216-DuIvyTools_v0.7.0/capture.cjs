/*
 * Capture the screenshots for the 0.7.0 article from the real workbench.
 *
 * The server is the real `dit web`; every picture is a headless Chrome shot of
 * the running page. Callouts are DOM overlays drawn in document coordinates, so
 * the clip and the rings agree even when the target sits below the fold.
 *
 * Usage: node capture.cjs <repo> <images-dir>
 */
const { spawn } = require("node:child_process");
const fs = require("node:fs");
const net = require("node:net");
const os = require("node:os");
const path = require("node:path");

const [, , REPO, OUT] = process.argv;
const CHROME = "C:\\Program Files (x86)\\Google\\Chrome\\Application\\chrome.exe";
const DIT = path.join(REPO, "DuIvyTools", "DuIvyTools", "DIT.py");
const FIXTURES = path.join(REPO, "Tests", "fixtures");
const GYRATE = path.join(FIXTURES, "xvg", "gyrate.xvg");
const MULTI_DAT = path.join(FIXTURES, "amber", "cpptraj", "multi_column.dat");
const MATRIX = path.join(FIXTURES, "amber", "cpptraj", "matrix_2d.dat");
const AGR = path.join(FIXTURES, "amber", "cpptraj", "grace_multi.agr");

const sleep = (ms) => new Promise((resolve) => setTimeout(resolve, ms));

function freePort() {
  return new Promise((resolve) => {
    const server = net.createServer();
    server.listen(0, "127.0.0.1", () => {
      const port = server.address().port;
      server.close(() => resolve(port));
    });
  });
}

async function main() {
  fs.mkdirSync(OUT, { recursive: true });
  const scratch = fs.mkdtempSync(path.join(os.tmpdir(), "dit-shots-"));
  const runs = path.join(scratch, "runs");
  fs.mkdirSync(runs, { recursive: true });

  const port = await freePort();
  const server = spawn(
    "python",
    [DIT, "web", "--port", String(port), "--no-browser", "--runs", runs],
    { cwd: scratch, stdio: ["ignore", "pipe", "pipe"] }
  );
  server.stderr.on("data", (chunk) => process.stderr.write(chunk));
  const base = `http://127.0.0.1:${port}`;
  for (let attempt = 0; attempt < 80; attempt += 1) {
    await sleep(300);
    try {
      if ((await fetch(base + "/")).ok) break;
    } catch (error) {
      /* not up yet */
    }
  }

  const profile = fs.mkdtempSync(path.join(os.tmpdir(), "dit-shots-chrome-"));
  const debugPort = await freePort();
  const chrome = spawn(
    CHROME,
    [
      "--headless=new",
      "--disable-gpu",
      "--hide-scrollbars",
      "--no-first-run",
      "--no-default-browser-check",
      `--user-data-dir=${profile}`,
      `--remote-debugging-port=${debugPort}`,
      "about:blank",
    ],
    { stdio: "ignore" }
  );

  let target = null;
  for (let attempt = 0; attempt < 80 && !target; attempt += 1) {
    await sleep(250);
    try {
      const list = await (await fetch(`http://127.0.0.1:${debugPort}/json/list`)).json();
      target = list.find((entry) => entry.type === "page") || null;
    } catch (error) {
      /* not up yet */
    }
  }
  if (!target) throw new Error("chrome did not start");

  const socket = new WebSocket(target.webSocketDebuggerUrl);
  await new Promise((resolve) => socket.addEventListener("open", resolve));

  let nextId = 0;
  const pending = new Map();
  socket.addEventListener("message", (event) => {
    const message = JSON.parse(event.data);
    const resolve = pending.get(message.id);
    if (resolve) {
      pending.delete(message.id);
      resolve(message);
    }
  });
  const send = (method, params = {}) =>
    new Promise((resolve) => {
      const id = (nextId += 1);
      pending.set(id, resolve);
      socket.send(JSON.stringify({ id, method, params }));
    });
  const evaluate = async (expression) => {
    const answer = await send("Runtime.evaluate", {
      expression,
      returnByValue: true,
      awaitPromise: true,
    });
    const failure = answer.result && answer.result.exceptionDetails;
    if (failure) {
      throw new Error(
        (failure.exception && failure.exception.description) || "evaluation failed"
      );
    }
    return answer.result && answer.result.result ? answer.result.result.value : undefined;
  };

  await send("Page.enable");
  await send("Runtime.enable");
  await send("Emulation.setDeviceMetricsOverride", {
    width: 1480,
    height: 980,
    deviceScaleFactor: 2,
    mobile: false,
  });

  /* ---------- helpers ---------- */

  /* Draw every ring in document coordinates (no scrolling) and return the union
     of the annotated boxes, so the clip and the drawing cannot drift apart. */
  const annotate = async (items) => {
    const union = await evaluate(`(function (items) {
      window.scrollTo(0, 0);
      document.querySelectorAll('.__anno').forEach(function (node) { node.remove(); });
      var sx = window.scrollX;
      var sy = window.scrollY;
      var docWidth = document.documentElement.scrollWidth;
      var union = null;
      items.forEach(function (item) {
        var element = document.querySelector(item.selector);
        if (!element) { return; }
        var box = element.getBoundingClientRect();
        var x = box.left + sx;
        var y = box.top + sy;
        if (!union) {
          union = { x: x, y: y, right: x + box.width, bottom: y + box.height };
        } else {
          union.x = Math.min(union.x, x);
          union.y = Math.min(union.y, y);
          union.right = Math.max(union.right, x + box.width);
          union.bottom = Math.max(union.bottom, y + box.height);
        }
        var ring = document.createElement('div');
        if (item.silent) { return; }
        ring.className = '__anno';
        ring.style.cssText =
          'position:absolute;pointer-events:none;z-index:2147483646;' +
          'border:2px solid #e11d48;border-radius:8px;' +
          'box-shadow:0 0 0 3px rgba(225,29,72,.14);' +
          'left:' + (x - 5) + 'px;top:' + (y - 5) + 'px;' +
          'width:' + (box.width + 10) + 'px;height:' + (box.height + 10) + 'px;';
        document.body.appendChild(ring);
        if (!item.label) { return; }
        var badge = document.createElement('div');
        badge.className = '__anno';
        badge.textContent = item.label;
        badge.style.cssText =
          'position:absolute;pointer-events:none;z-index:2147483647;' +
          'background:#e11d48;color:#fff;white-space:nowrap;' +
          'font:600 12px/1.5 system-ui,-apple-system,Segoe UI,sans-serif;' +
          'padding:2px 8px;border-radius:6px;';
        document.body.appendChild(badge);
        var size = badge.getBoundingClientRect();
        var left = x - 5;
        var top = y - size.height - 6;
        if (item.placement === 'below') {
          top = y + box.height + 6;
        } else if (item.placement === 'left') {
          left = x - size.width - 8;
          top = y + box.height / 2 - size.height / 2;
        } else if (top < 2) {
          top = y + box.height + 6;
        }
        left = Math.min(Math.max(4, left), docWidth - size.width - 4);
        badge.style.left = left + 'px';
        badge.style.top = top + 'px';
      });
      return union;
    })(${JSON.stringify(items)})`);
    await sleep(250);
    return union;
  };

  const clearAnnotations = () =>
    evaluate(`(function () {
      document.querySelectorAll('.__anno').forEach(function (node) { node.remove(); });
      return true;
    })()`);

  /* ``box`` is a document rectangle, or null for the first screen. */
  const shot = async (name, box, pad) => {
    const params = { format: "png", fromSurface: true };
    if (box) {
      const margin = pad === undefined ? 14 : pad;
      params.clip = {
        x: Math.max(0, box.x - margin),
        y: Math.max(0, box.y - margin),
        width: box.right - box.x + margin * 2,
        height: box.bottom - box.y + margin * 2,
        scale: 1,
      };
      params.captureBeyondViewport = true;
    }
    const answer = await send("Page.captureScreenshot", params);
    const file = path.join(OUT, name);
    fs.writeFileSync(file, Buffer.from(answer.result.data, "base64"));
    console.log(`  ${name.padEnd(28)} ${(fs.statSync(file).size / 1024).toFixed(0)} KB`);
  };

  const boxOf = async (selector) =>
    evaluate(`(function () {
      window.scrollTo(0, 0);
      var element = document.querySelector(${JSON.stringify(selector)});
      if (!element) { return null; }
      var box = element.getBoundingClientRect();
      return {
        x: box.left + window.scrollX,
        y: box.top + window.scrollY,
        right: box.left + window.scrollX + box.width,
        bottom: box.top + window.scrollY + box.height,
      };
    })()`);

  const fillPath = async (value, index) => {
    await evaluate(`(function () {
      var inputs = document.querySelectorAll('#pathRows .path-input');
      var input = inputs[${index || 0}];
      if (!input) { return false; }
      input.value = ${JSON.stringify(value)};
      input.dispatchEvent(new Event('input', { bubbles: true }));
      return true;
    })()`);
    await sleep(1900);
  };

  const checkColumns = async (count) => {
    await evaluate(`(function () {
      var inputs = document.querySelectorAll('#columnsBody input[type="checkbox"]');
      var picked = 0;
      inputs.forEach(function (input) {
        if (picked >= ${count}) { return; }
        if (!input.checked) { input.click(); }
        picked += 1;
      });
      return picked;
    })()`);
    await sleep(700);
  };

  const draw = async () => {
    await evaluate(`(function () {
      document.getElementById('renderBtn').click();
      return true;
    })()`);
    for (let attempt = 0; attempt < 150; attempt += 1) {
      await sleep(400);
      const state = await evaluate(`(function () {
        var button = document.getElementById('renderBtn');
        var image = document.getElementById('chartImg');
        var frame = document.getElementById('chartFrame');
        var card = document.getElementById('chartDocument');
        return {
          idle: !!button && !button.disabled,
          image: !!image && !image.hidden && image.naturalWidth > 0,
          frame: !!frame && !frame.hidden,
          document: !!card && !card.hidden,
        };
      })()`);
      if (state.idle && (state.image || state.frame || state.document) && attempt > 3) {
        await sleep(1300);
        return state;
      }
    }
    throw new Error("the figure never appeared");
  };

  const goto = async (url) => {
    await send("Page.navigate", { url });
    await sleep(2600);
  };

  /* ---------- 1. overview ---------- */

  await goto(base + "/?command=xvg_show");
  await annotate([
    { selector: ".column-commands", label: "1  Commands" },
    { selector: ".column-workspace", label: "2  Files and result" },
    { selector: ".column-params", label: "3  Parameters" },
  ]);
  await shot("02-workbench.png", null);
  await clearAnnotations();

  /* ---------- 2. path row and its picker button ---------- */

  await fillPath(GYRATE);
  const pathRow = await annotate([
    { selector: "#pathRows .path-row", silent: true },
    { selector: "#pathRows .path-browse", label: "Click to choose", placement: "left" },
  ]);
  await shot("03-path-row.png", pathRow);
  await clearAnnotations();

  /* ---------- 3. auto fill ---------- */

  await annotate([
    { selector: '.field[data-param="legends"]' },
    { selector: '.field[data-param="xlabel"]' },
    { selector: '.field[data-param="ylabel"]' },
    { selector: '.field[data-param="title"]' },
  ]);
  await shot("04-autofill.png", await boxOf("#commandPanel"));
  await clearAnnotations();

  /* ---------- 4. parameter card ---------- */

  await evaluate(`(function () {
    var title = document.querySelector('#params .field[data-param="xlabel"] .field-title');
    if (!title) { return false; }
    title.dispatchEvent(new MouseEvent('mouseenter'));
    return true;
  })()`);
  await sleep(700);
  await shot("06-param-tip.png", null);
  await evaluate(`(function () {
    var title = document.querySelector('#params .field[data-param="xlabel"] .field-title');
    if (title) { title.dispatchEvent(new MouseEvent('mouseleave')); }
    return true;
  })()`);
  await sleep(400);

  /* ---------- 5. result ---------- */

  await draw();
  const resultBox = await annotate([
    { selector: "#engineField" },
    { selector: ".format-field" },
    { selector: "#renderBtn" },
    { selector: "#chartCard" },
  ]);
  await shot("07-result.png", resultBox);
  await clearAnnotations();

  /* ---------- 6. plotly and the height grip ---------- */

  await evaluate(`(function () {
    var engine = document.getElementById('engineSelect');
    engine.value = 'plotly';
    engine.dispatchEvent(new Event('change', { bubbles: true }));
    return true;
  })()`);
  await sleep(600);
  await draw();
  await sleep(1800);
  const plotlyBox = await annotate([
    { selector: "#chartCard", silent: true },
    { selector: "#chartResizer", label: "Drag to change the height", placement: "below" },
  ]);
  await shot("08-plotly.png", plotlyBox, 48);
  await clearAnnotations();

  /* ---------- 7. style panel ---------- */

  /* Back to matplotlib: the style sheet only applies to that engine. */
  await evaluate(`(function () {
    var engine = document.getElementById('engineSelect');
    engine.value = 'matplotlib';
    engine.dispatchEvent(new Event('change', { bubbles: true }));
    return true;
  })()`);
  await sleep(600);
  await evaluate(`(function () {
    document.getElementById('tabStyle').click();
    return true;
  })()`);
  await sleep(700);
  const styleBox = await boxOf("#stylePanel");
  if (styleBox) {
    styleBox.bottom = Math.min(styleBox.bottom, styleBox.y + 860);
  }
  await shot("09-style.png", styleBox);
  await evaluate(`(function () {
    document.getElementById('tabCommand').click();
    return true;
  })()`);
  await sleep(500);

  /* ---------- 8. result and history ---------- */

  await shot("10-history.png", await boxOf("#workspace"));

  /* ---------- 9. columns panel (a command that has one) ---------- */

  await goto(base + "/?command=dat_show");
  await fillPath(MULTI_DAT);
  await checkColumns(3);
  await annotate([{ selector: "#columnsPanel" }]);
  await shot("05-columns.png", await boxOf("#columnsPanel"));
  await clearAnnotations();
  await draw();
  await shot("13-dat-show.png", await boxOf("#chartCard"));

  /* ---------- 10. dat_matrix ---------- */

  await goto(base + "/?command=dat_matrix");
  await fillPath(MATRIX);
  await draw();
  await shot("13b-dat-matrix.png", await boxOf("#chartCard"));

  /* ---------- 11. agr_show ---------- */

  await goto(base + "/?command=agr_show");
  await fillPath(AGR);
  await checkColumns(3);
  await draw();
  await shot("14-agr.png", await boxOf("#chartCard"));

  /* ---------- 12. the plotly html, opened offline ---------- */

  let htmlFile = null;
  const walk = (dir) => {
    for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
      const full = path.join(dir, entry.name);
      if (entry.isDirectory()) {
        walk(full);
      } else if (entry.name.endsWith(".html")) {
        if (!htmlFile || fs.statSync(full).mtimeMs > fs.statSync(htmlFile).mtimeMs) {
          htmlFile = full;
        }
      }
    }
  };
  walk(runs);
  if (htmlFile) {
    await send("Page.navigate", { url: "file:///" + htmlFile.replace(/\\/g, "/") });
    await sleep(4000);
    await shot("16-html-offline.png", null);
  } else {
    console.log("  [skip] 16-html-offline.png: no html artifact");
  }

  socket.close();
  chrome.kill();
  server.kill();
  console.log("\ndone");
}

main().catch((error) => {
  console.error("FAILED:", error && error.message ? error.message : error);
  process.exit(1);
});
