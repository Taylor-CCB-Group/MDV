import { render } from "@testing-library/react";
import { useEffect } from "react";
import { describe, expect, test } from "vitest";
import { useListenerKey } from "@/react/hooks/useListenerKey";

function KeyReporter({ onKey }: { onKey: (key: string) => void }) {
    const key = useListenerKey("join");
    useEffect(() => {
        onKey(key);
    }, [key, onKey]);
    return null;
}

describe("useListenerKey", () => {
    test("two chart roots get different keys, as one DataStore's listeners need", () => {
        // each MDV chart is its own React root, where `useId` would give both the same id
        const keys: string[] = [];
        const onKey = (key: string) => keys.push(key);
        const first = render(<KeyReporter onKey={onKey} />);
        const second = render(<KeyReporter onKey={onKey} />);
        expect(new Set(keys).size).toBe(2);

        // and a key stays the same across re-renders
        first.rerender(<KeyReporter onKey={onKey} />);
        expect(new Set(keys).size).toBe(2);
        first.unmount();
        second.unmount();
    });
});
