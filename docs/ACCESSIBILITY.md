# Accesibilidad de la GUI

**Objetivo:** que la app sea usable con teclado, lector de pantalla y bajo
contraste razonable, sin prometer más de lo que Streamlit permite controlar.
Referencia: **WCAG 2.2 nivel AA** en lo aplicable a una app Streamlit.

## Lo que ya está implementado (v2.0.0)

| Área | Implementación |
|---|---|
| Estructura | Cabecera con contexto, perfil e idioma; navegación por secciones con botones etiquetados; una sola `h1` visual por página (subtítulo). |
| Formularios | Todos los widgets llevan `label` comprensible; cuando el label se oculta visualmente (`label_visibility="collapsed"`) sigue existiendo para lectores de pantalla. |
| Figuras SVG | Las raíces SVG declaran `role="img"`, `aria-label`/`aria-labelledby` y `<title>`; los elementos del navegador tienen `<title>` con su dato. |
| Equivalente textual | Toda figura del navegador tiene debajo su tabla de «elementos en pantalla» con los mismos datos; el usuario no depende del dibujo. |
| Color | El color nunca es el único indicador: se acompaña de icono y texto (estados ✅/⏭️/❌, clases de evidencia, leyendas). |
| Idioma | Selector es/en/zh; el contenido científico (ids, estados técnicos) conserva el valor original. |
| Teclado | Controles nativos de Streamlit (selectbox, radio, botones, descargas) navegables con Tab/Enter; el zoom del navegador se controla con campos etiquetados. |
| Descargas | Botones con nombre de archivo o texto («⬇️ run.json», «⬇️ informe»), no solo un icono. |

## Herramienta de auditoría

```bash
python3 tools/gui/a11y_audit.py          # informe
python3 tools/gui/a11y_audit.py --check  # exit 1 si hay violaciones
python3 tools/gui/a11y_audit.py --json
```

Comprueba de forma estática: `st.image` sin `caption`/`alt`, raíces SVG sin
`role="img"` + nombre accesible + `<title>`, y botones/expanders con etiqueta
solo de emoji. Estado actual: **0 violaciones** en 120 ficheros de `webapp/`.
La cubre `tests/test_accessibility.py`.

## Limitaciones conocidas (honestas)

1. **Chrome de Streamlit**: el orden de foco, el `file_uploader` y algunos
   mensajes internos no se pueden estilizar/etiquetar desde la app.
2. **Tablas**: `st.dataframe` es un componente virtualizado; los lectores de
   pantalla lo leen como grid, no como tabla HTML semántica. Para datos clave
   se ofrece descarga TSV y captions con el resumen.
3. **SVG interactivo**: el clic directo en genes no es accesible por teclado;
   por eso existe la tabla equivalente y los botones «Ver en el dibujo».
4. **Contraste**: el tema claro por defecto se eligió por contraste; no hay
   auditoría automática de todas las combinaciones de color (pendiente).
5. **Idioma del documento**: Streamlit no expone `<html lang>`; se mitiga con
   el selector de idioma, pero el atributo no se puede fijar desde la app.

## Checklist manual antes de una release

- [ ] Recorrer Inicio → Empezar → resultado completo solo con teclado.
- [ ] Activar un lector de pantalla (NVDA/VoiceOver) y comprobar contexto,
      nav, wizard y resultado.
- [ ] Zoom 200 % sin pérdida de contenido ni solapamientos.
- [ ] Revisar contraste del tema con una herramienta (p. ej. axe DevTools).
- [ ] Verificar que ninguna figura queda sin caption/tabla equivalente.
- [ ] Ejecutar `python3 tools/gui/a11y_audit.py --check`.

---

_Última modificación: 2026-12-01._
