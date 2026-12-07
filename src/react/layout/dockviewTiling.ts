/**
 * Our tiling format to dockview's and back. Dockview is how a tiling is shown and edited; what the
 * workspace keeps is always our format (`tiling.ts`), so another tiling library could replace
 * dockview without changing it.
 */
import { Orientation, type SerializedDockview } from "dockview-react";
import { isTileSplit, MIN_TILE, type Tile, type Tiling, tidy } from "./tiling";

type GridNode = SerializedDockview["grid"]["root"];
export type TilePanel = { id: string; title: string };

/** Dockview's grid alternates direction with depth, starting from the root's. */
const across = (split: "row" | "column") => (split === "row" ? "column" : "row");

/** `tabComponent` names the component that draws a panel's tab, if not dockview's own. */
export function toDockview(
    { root, height }: Tiling,
    width: number,
    panels: readonly TilePanel[],
    tabComponent?: string,
): SerializedDockview {
    const node = (tile: Tile, size: number, w: number, h: number): GridNode => {
        if (!isTileSplit(tile)) {
            const views = typeof tile === "string" ? [tile] : tile.tabs;
            const activeView = typeof tile === "string" ? tile : tile.active;
            return { type: "leaf", size, data: { id: `group-${views[0]}`, views, activeView } };
        }
        const row = tile.split === "row";
        return {
            type: "branch",
            size,
            data: tile.children.map((child, n) => {
                const length = ((row ? w : h) * tile.sizes[n]) / 100;
                // a child split the same way as its parent would come out turned; tidy tilings have none
                const turned = isTileSplit(child) && child.split === tile.split;
                const inner: Tile = turned ? { split: across(tile.split), sizes: [100], children: [child] } : child;
                return node(inner, length, row ? length : w, row ? h : length);
            }),
        };
    };
    const tree: Tile = isTileSplit(root) ? root : { split: "row", sizes: [100], children: [root] };
    const row = tree.split === "row";
    const titles = new Map(panels.map(({ id, title }) => [id, title]));
    return {
        grid: {
            root: node(tree, row ? height : width, width, height),
            width,
            height,
            orientation: row ? Orientation.HORIZONTAL : Orientation.VERTICAL,
        },
        panels: Object.fromEntries(
            [...titles].map(([id, title]) => [
                id,
                {
                    id,
                    contentComponent: "chart",
                    tabComponent,
                    title: title || id,
                    params: { chartId: id },
                    renderer: "always",
                    minimumWidth: MIN_TILE.width / 2,
                    minimumHeight: MIN_TILE.height / 2,
                },
            ]),
        ),
    };
}

/** Dockview's layout in our format, or undefined if it has no charts. `height` is the tiling's. */
export function fromDockview({ grid }: SerializedDockview, height: number): Tiling | undefined {
    const node = (n: GridNode, split: "row" | "column"): Tile | undefined => {
        if (!Array.isArray(n.data)) {
            const { views, activeView } = n.data;
            if (!views.length) return undefined;
            return views.length === 1 ? views[0] : { tabs: [...views], active: activeView ?? views[0] };
        }
        const kept = n.data.flatMap((child: GridNode) => {
            const tile = node(child, across(split));
            return tile === undefined ? [] : [{ tile, size: child.size ?? 0 }];
        });
        if (!kept.length) return undefined;
        if (kept.length === 1) return kept[0].tile;
        const sum = kept.reduce((all, { size }) => all + size, 0);
        return {
            split,
            sizes: kept.map(({ size }) => (sum ? (100 * size) / sum : 100 / kept.length)),
            children: kept.map(({ tile }) => tile),
        };
    };
    const root = node(grid.root, grid.orientation === Orientation.HORIZONTAL ? "row" : "column");
    return root === undefined ? undefined : { root: tidy(root), height };
}
