import { useState } from "react";

let nextListenerKey = 0;

/**
 * A `DataStore.addListener` key unique to this hook instance across the whole page.
 *
 * Listeners are keyed: a duplicate key silently replaces the existing listener, and cleanup
 * removes by key, so two charts sharing a key break each other. `useId` is not enough: each
 * chart is its own React root, and ids are only unique within a root.
 */
export function useListenerKey(prefix: string): string {
    const [key] = useState(() => `${prefix}-${nextListenerKey++}`);
    return key;
}
