import {
    ChartBarIcon,
    ChartNoAxesColumnIcon,
    ChartScatterIcon,
    type LucideIcon,
    Table2Icon,
    TypeIcon,
} from "lucide-react";
import type { MouseEvent } from "react";
import type { Point } from "./types";

/** An icon for a kind of chart. */
export function chartIcon(type: string): LucideIcon {
    if (/scatter|viv|spatial|umap/i.test(type)) return ChartScatterIcon;
    if (/table/i.test(type)) return Table2Icon;
    if (/text|markdown/i.test(type)) return TypeIcon;
    if (/row|bar|histogram/i.test(type)) return ChartBarIcon;
    return ChartNoAxesColumnIcon;
}

/** Where a menu opened by a button goes: below its left edge. */
export const pointOf = (e: MouseEvent): Point => {
    const rect = e.currentTarget.getBoundingClientRect();
    return { x: rect.left, y: rect.bottom };
};
