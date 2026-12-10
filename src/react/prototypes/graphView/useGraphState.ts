/**
 * PROTOTYPE (graph view, #784) — throwaway. The state every host of the graph view shares: the
 * model, read live; what is selected; whether it is open; and "Show in graph" opening it.
 */
import { useEffect, useState } from "react";
import type ChartManager from "@/charts/ChartManager";
import { buildGraphModel, SHOW_IN_GRAPH } from "./model";

/** Open the graph with nothing new selected (e.g. from a menu). */
export const OPEN_GRAPH = "mdv-prototype:open-graph";
export function openGraph() {
    window.dispatchEvent(new CustomEvent(OPEN_GRAPH));
}

/** Read from an observer: the model reads the runtime's observable graph. */
export function useGraphState(cm: ChartManager, initiallyOpen: boolean) {
    const [selected, setSelected] = useState<string>();
    const [open, setOpen] = useState(initiallyOpen);
    // charts come and go outside MobX: refresh the model on chart events, and now and then
    const [tick, setTick] = useState(0);
    useEffect(() => {
        const id = `graph-view-prototype-${Math.random()}`;
        cm.addListener(id, () => setTick((t) => t + 1));
        const timer = window.setInterval(() => setTick((t) => t + 1), 2000);
        return () => {
            cm.removeListener(id);
            window.clearInterval(timer);
        };
    }, [cm]);
    useEffect(() => {
        const onShow = (e: Event) => {
            setSelected((e as CustomEvent<{ itemId: string }>).detail.itemId);
            setOpen(true);
        };
        const onOpen = () => setOpen(true);
        window.addEventListener(SHOW_IN_GRAPH, onShow);
        window.addEventListener(OPEN_GRAPH, onOpen);
        return () => {
            window.removeEventListener(SHOW_IN_GRAPH, onShow);
            window.removeEventListener(OPEN_GRAPH, onOpen);
        };
    }, []);
    void tick;
    const model = buildGraphModel(cm);
    return { cm, model, selected, onSelect: setSelected, open, onOpen: setOpen };
}
