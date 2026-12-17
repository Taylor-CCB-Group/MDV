import { vi } from "vitest";

/**
 * Makes `crypto.getRandomValues` give each call a different sequence, so names made with it
 * differ by construction rather than by chance. The first bytes count calls; the rest are zero.
 * Returns the spy, for `mockRestore`.
 */
export function distinctRandom() {
    let call = 0;
    return vi.spyOn(crypto, "getRandomValues").mockImplementation(<T extends ArrayBufferView | null>(array: T): T => {
        if (array instanceof Uint8Array) {
            array.fill(0);
            let k = call++;
            array[0] = k % 10;
            k = Math.floor(k / 10);
            for (let i = 1; i < array.length && k > 0; i++) {
                array[i] = k % 36;
                k = Math.floor(k / 36);
            }
        }
        return array;
    });
}
