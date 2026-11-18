--- Number the headings of the supplementary material S1, S1.1, S1.2, S2, ...
---
--- The supplementary files set `number-sections: false` and carry no number in
--- their headings; this filter writes the number in front of each heading's
--- text, by level, as number-sections would but with the prefix "S": a level
--- restarts when a shallower one advances. Headings with the class
--- `unnumbered` (or `-`) are left as they are and do not advance the count.
--- R/xref.R (xref_labels()) computes the same numbers from the source, so
--- that si("sec-si-...") cites a heading by the number shown here.
---
--- Listed after the `quarto` sentinel in the `filters` option. It does not
--- touch the captions or the cross-references that supplement-numbering.lua
--- closes up: the number it inserts is one string ("S1.2"), never a lone "S"
--- followed by a separator.

local counters = {0, 0, 0, 0, 0, 0}

function Header(el)
  if el.classes:includes("unnumbered") or el.classes:includes("-") then
    return nil
  end
  local level = el.level
  counters[level] = counters[level] + 1
  for i = level + 1, #counters do
    counters[i] = 0
  end
  local parts = {}
  for i = 1, level do
    parts[#parts + 1] = tostring(counters[i])
  end
  el.content:insert(1, pandoc.Space())
  el.content:insert(1, pandoc.Str("S" .. table.concat(parts, ".")))
  return el
end
