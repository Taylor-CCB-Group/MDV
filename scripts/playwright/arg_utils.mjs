const FLAGS_WITH_VALUES = new Set([
    "--project",
    "-p",
    "--workers",
    "-j",
    "--grep",
    "-g",
    "--grep-invert",
    "--reporter",
    "--config",
    "--retries",
    "--shard",
    "--timeout",
    "--trace",
    "--output",
]);

/**
 * Strip a leading literal `--` (injected when callers run `pnpm run playwright-* -- ...`)
 * so Playwright receives flags and spec paths directly instead of treating them as `--` passthrough.
 */
export function normalizeRunnerArgs(args) {
    let start = 0;
    while (start < args.length && args[start] === "--") {
        start += 1;
    }
    return args.slice(start);
}

export function hasFlag(args, prefix) {
    return args.some((arg) => arg === prefix || arg.startsWith(`${prefix}=`));
}

export function hasPositionalArgs(args) {
    for (let index = 0; index < args.length; index += 1) {
        const arg = args[index];
        if (arg === "--") {
            return index < args.length - 1;
        }
        if (!arg.startsWith("-")) {
            return true;
        }
        if (FLAGS_WITH_VALUES.has(arg)) {
            index += 1;
        }
    }
    return false;
}
