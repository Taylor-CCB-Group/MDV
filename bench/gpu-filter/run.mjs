// Runs the GPU filter benchmark in Chrome and prints the results as JSON.
//   node bench/gpu-filter/run.mjs [--headed] [--n=100000,1000000] [--reps=10] [--page=store.html]
import { chromium } from "@playwright/test";
import { createServer } from "vite";

const arg = (name) => process.argv.find((a) => a.startsWith(`--${name}=`))?.split("=")[1];
const headed = process.argv.includes("--headed");
const query = new URLSearchParams();
if (arg("n")) query.set("n", arg("n"));
if (arg("reps")) query.set("reps", arg("reps"));

const server = await createServer({ configFile: new URL("./vite.config.mts", import.meta.url).pathname });
await server.listen();
const page_ = arg("page") ?? "";
const url = `${server.resolvedUrls.local[0]}${page_}?${query}`;
const browser = await chromium.launch({
    channel: "chrome",
    headless: !headed,
    args: ["--enable-unsafe-webgpu", "--enable-gpu", "--ignore-gpu-blocklist"],
});
try {
    const page = await browser.newPage();
    page.on("console", (m) => m.type() === "error" && console.error("[page]", m.text()));
    await page.goto(url);
    await page.waitForFunction(() => window.__bench || window.__benchError, null, { timeout: 15 * 60_000 });
    const error = await page.evaluate(() => window.__benchError);
    if (error) throw new Error(error);
    console.log(JSON.stringify(await page.evaluate(() => window.__bench), null, 2));
} finally {
    await browser.close();
    await server.close();
}
