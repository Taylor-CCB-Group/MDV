/**
 * PROTOTYPE (analyses across regions, docs/design/analyses-across-regions.md) — throwaway, dev
 * builds only. Open a project with several spatial samples with `?samples=A`, `B` or `C` to try one
 * analysis spanning every sample, each computed only when pulled. Not for main.
 */
import { createElement } from "react";
import type ChartManager from "@/charts/ChartManager";
import { createMdvPortal } from "@/react/react_utils";
import SamplesPanel, { VARIANTS, type Variant } from "./SamplesPanel";
import "./samplesAnalysis.css";

export const isSamplesVariant = (v: string | null): v is Variant => VARIANTS.includes(v as Variant);

export function startSamplesAnalysis(cm: ChartManager, variant: Variant) {
    const mount = () => {
        const host = document.createElement("div");
        Object.assign(host.style, {
            position: "fixed",
            left: "0",
            right: "0",
            bottom: "0",
            zIndex: "20",
            pointerEvents: "none",
        });
        document.body.appendChild(host);
        createMdvPortal(createElement(SamplesPanel, { cm, initial: variant }), host, undefined, cm);
    };
    const loaded = (cm as unknown as { _toLoadCharts?: Set<unknown> })._toLoadCharts === undefined;
    if (loaded && Object.keys(cm.charts).length) {
        mount();
        return;
    }
    const id = "samples-analysis-start";
    cm.addListener(id, (type: string) => {
        if (type !== "view_loaded") return;
        cm.removeListener(id);
        mount();
    });
}
