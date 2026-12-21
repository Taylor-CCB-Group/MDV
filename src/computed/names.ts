/**
 * Names for new computed nodes and the derived tables they write. People editing one project each
 * make names before either saves, and the project's analyses refuse a node id or table two of them
 * share (`documentKinds.ts`), so a name checked against one browser's graph is not enough: a new
 * one carries a short random part after what it is named after (`cells_patches-3kf9q`). Names
 * made from a new one (its grid, `cells_patches-3kf9q_grid`) share its random part.
 */

const ALPHABET = "0123456789abcdefghijklmnopqrstuvwxyz";

/** A digit, then four letters or digits: a name ending `-<digit>xxxx` was made by `freshName`. */
const RANDOM_PART = /-\d[a-z0-9]{4}$/;

function randomPart(): string {
    const bytes = crypto.getRandomValues(new Uint8Array(5));
    return [...bytes].map((b, i) => (i === 0 ? String(b % 10) : ALPHABET[b % ALPHABET.length])).join("");
}

/** `base` with a random part, one `taken` says is not in use here. */
export function freshName(base: string, taken: (name: string) => boolean): string {
    for (;;) {
        const name = `${base}-${randomPart()}`;
        if (!taken(name)) return name;
    }
}

/**
 * `base`, or `base_2`, `base_3`… if it is taken here: for a name made from a fresh one (a grid's
 * id after its table), which another browser can't have made.
 */
export function uniqueName(base: string, taken: (name: string) => boolean): string {
    let name = base;
    for (let i = 2; taken(name); i++) name = `${base}_${i}`;
    return name;
}

/** What a name was made from: its random part, or the number of an older copy (`_2`), dropped. */
export function nameBase(name: string): string {
    return RANDOM_PART.test(name) ? name.replace(RANDOM_PART, "") : name.replace(/_\d+$/, "");
}
