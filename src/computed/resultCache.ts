/**
 * Results by content key, least recently used dropped first, within an entry count and a byte
 * budget. One per op, so values are typed. In memory only: a result is reproducible from its spec, so losing one costs a recompute.
 */
export class ResultCache<V> {
    private readonly entries = new Map<string, { value: V; bytes: number }>();
    private bytes = 0;

    constructor(
        readonly maxEntries = 64,
        readonly maxBytes = 256 * 1024 * 1024,
    ) {}

    get size() {
        return this.entries.size;
    }

    has(key: string) {
        return this.entries.has(key);
    }

    /** The value, now most recently used. */
    get(key: string): V | undefined {
        const e = this.entries.get(key);
        if (!e) return undefined;
        this.entries.delete(key);
        this.entries.set(key, e);
        return e.value;
    }

    /** A value larger than the whole budget is not kept. */
    set(key: string, value: V, bytes = 0) {
        this.delete(key);
        if (bytes > this.maxBytes) return;
        this.entries.set(key, { value, bytes });
        this.bytes += bytes;
        for (const [k] of this.entries) {
            if (this.entries.size <= this.maxEntries && this.bytes <= this.maxBytes) break;
            this.delete(k);
        }
    }

    clear() {
        this.entries.clear();
        this.bytes = 0;
    }

    delete(key: string) {
        const e = this.entries.get(key);
        if (!e) return;
        this.entries.delete(key);
        this.bytes -= e.bytes;
    }
}

/** Bytes held by the typed arrays among a result's own values, one level deep. */
export function typedArrayBytes(result: object): number {
    let n = 0;
    for (const v of Object.values(result)) if (ArrayBuffer.isView(v)) n += v.byteLength;
    return n;
}
