/**
 * What a card reads of a class chart's own UI (its title bar, menu and reset button), whichever
 * runtime built the chart.
 */
import type { AnyChart } from "@/charts/chartHost";
import type { ChartAction, ChartSummary, Point } from "@/react/chartCard/types";

/** What `ContextMenu` accepts. */
type LegacyMenuItem = {
    text: string;
    ghosted?: boolean;
    subitems?: LegacyMenuItem[];
    func?: (e: MouseEvent) => void;
};

/** Title bar icons whose job the workspace does itself, or (position lock) that belong to a pane. */
const WORKSPACE_OWNED_ICONS = new Set([
    "remove filter",
    "more",
    "settings",
    "duplicate chart",
    "full screen",
    "exit full screen",
    "remove chart",
    "lock position",
]);

/** A title bar icon's label is only held by its tooltip; see `BaseChart.addMenuIcon`. */
function iconLabel(icon: Element): string {
    if (!("_tippy" in icon)) return "";
    const tip = icon._tippy;
    if (!tip || typeof tip !== "object" || !("props" in tip)) return "";
    const { props } = tip;
    if (!props || typeof props !== "object" || !("content" in props)) return "";
    return typeof props.content === "string" ? props.content : "";
}

const clickAt = ({ x, y }: Point) => new MouseEvent("click", { bubbles: true, clientX: x, clientY: y });
const capitalise = (text: string) => text.charAt(0).toUpperCase() + text.slice(1);

export function chartSummary(chart: AnyChart, dataSource: string): ChartSummary {
    return {
        id: chart.config.id,
        title: chart.config.title || chart.config.type,
        type: chart.config.type,
        dataSource,
        description: chart.config.legend || "",
        // every chart shows its reset button while, and only while, it is filtering
        filtering: chart.resetButton.style.display !== "none",
    };
}

/** Calls `report` when the chart's title or filtering state changes; returns how to stop. */
export function watchChartUi(chart: AnyChart, report: () => void): () => void {
    const observer = new MutationObserver(report);
    observer.observe(chart.title, { childList: true, characterData: true, subtree: true });
    observer.observe(chart.resetButton, { attributes: true, attributeFilter: ["style"] });
    return () => observer.disconnect();
}

/** The start of the menu item `BaseChart` adds to an old chart that can be converted to a newer one. */
const CONVERSION_ITEM = "convert to ";

/**
 * What the chart's own title bar and menu offer, apart from what the workspace does itself. Without
 * `conversion`, not the item converting an old chart, which only the old runtime can do (it
 * replaces the chart in its own view).
 */
export function chartActions(chart: AnyChart, { conversion = true }: { conversion?: boolean } = {}): ChartAction[] {
    const actions: ChartAction[] = [];
    for (const icon of chart.menuSpace.children) {
        const label = iconLabel(icon);
        if (!label || WORKSPACE_OWNED_ICONS.has(label.toLowerCase()) || icon === chart.legendIcon) continue;
        actions.push({
            id: `icon:${label}`,
            label: capitalise(label),
            disabled: false,
            run: (at) => icon.dispatchEvent(clickAt(at)),
        });
    }
    const addItems = (items: LegacyMenuItem[], prefix: string) => {
        for (const item of items) {
            if (!conversion && !prefix && item.text.startsWith(CONVERSION_ITEM)) continue;
            const label = prefix ? `${prefix}: ${item.text}` : capitalise(item.text);
            if (item.subitems) addItems(item.subitems, label);
            else {
                actions.push({
                    id: `menu:${label}`,
                    label,
                    disabled: !!item.ghosted,
                    run: (at) => item.func?.(clickAt(at)),
                });
            }
        }
    };
    addItems(chart.contextMenu.setItemFunction(undefined), "");
    return actions;
}
